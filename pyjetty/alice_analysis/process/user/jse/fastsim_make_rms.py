#!/usr/bin/env python3
"""
Response matrices from a fast-simulation file (AnalysisResultsFastSim.root
from eff_smear_run3.py --ENC), e.g. for the Herwig generator-dependence
systematic. Equivalent to running anchmc_find_jets.py + make_rms_etc.py on a
full-simulation file, in one step and without an intermediate parquet:

  1. read tree_Particle_gen (truth) and tree_Particle (fast-sim tracks, with
     ParticleMCIndex = index of the track's truth particle within its event)
  2. per event: cluster detector- and particle-level jets, remove jets with a
     track above HIGH_TRACK_PT, reject pT-hat outlier events, match det/part
     jets -- using the SAME functions and cuts as anchmc_find_jets.py
  3. hand the per-jet table, in memory, to make_rms_etc.main(), so the
     response matrices are made by exactly the same code as the nominal

Labels: both levels use the particle's index within its event in
tree_Particle_gen, so make_rms_etc.py's pair matching works as for the full
simulation.

Weights: Herwig events are unweighted within a pT-hat bin; pass that bin's
scale factor (sigma/N, e.g. scale_f_nb_per_event from
extract_herwig_scalefactors.py) with --weight. It is stored as mc_weight.

pT-hat: needed for the pT-hat outlier rejection. It is not in the fast-sim
file, so it is read from the generator file (--gen-file AnalysisResultsGen.root,
tree_ParentParton_jse: pT of the outgoing hard partons, ScatStatus == 2).
Without --gen-file the outlier rejection is skipped (with a warning).

Any option not listed below is passed on to make_rms_etc.py (e.g. --zcut,
--weight-den, --pair-deta-cut, --pair-dphi-cut).

Usage:
  python fastsim_make_rms.py AnalysisResultsFastSim.root --gen-file AnalysisResultsGen.root \\
         --weight 3.52e-4 -o response.root
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
import uproot
import awkward as ak

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import anchmc_find_jets as afj           # noqa: E402  (jet finding: same code as the nominal)
import make_rms_etc                      # noqa: E402  (response matrices: same code as the nominal)

import fastjet                           # noqa: E402


def read_tree(path, name, columns):
    with uproot.open(path) as f:
        return f[name].arrays(columns, library="pd")


def split_by_event(df, ev_col="ev_id"):
    """dict ev_id -> row slice of df (df sorted by ev_id, stable)."""
    ev = df[ev_col].to_numpy()
    if len(ev) == 0:
        return {}
    starts = np.flatnonzero(np.r_[True, ev[1:] != ev[:-1]])
    stops = np.r_[starts[1:], len(ev)]
    return {int(ev[a]): (a, b) for a, b in zip(starts, stops)}


def read_pthat(gen_file):
    """ev_id -> pT-hat = max pT of the outgoing hard partons (ScatStatus == 2)."""
    p = read_tree(gen_file, "PWGHF_TreeCreator/tree_ParentParton_jse",
                  ["ev_id", "ParticlePx", "ParticlePy", "ScatStatus"])
    p = p[p["ScatStatus"] == 2]
    pt = np.hypot(p["ParticlePx"].to_numpy(), p["ParticlePy"].to_numpy())
    s = pd.Series(pt).groupby(p["ev_id"].to_numpy().astype(np.int64)).max()
    return s.to_dict()


def find_jets(fastsim_file, weight, pthat_by_event, pthat_outlier_factor):
    # truth particles; ParticleMCIndex refers to the row position within the
    # event in THIS tree's order -> compute it before any sorting
    truth = read_tree(fastsim_file, "tree_Particle_gen",
                      ["run_number", "ev_id", "ParticlePt", "ParticleEta", "ParticlePhi", "ParticlePID"])
    truth["label"] = truth.groupby(["run_number", "ev_id"], sort=False).cumcount().to_numpy()
    truth = truth.sort_values("ev_id", kind="stable").reset_index(drop=True)

    det = read_tree(fastsim_file, "tree_Particle",
                    ["run_number", "ev_id", "ParticlePt", "ParticleEta", "ParticlePhi", "ParticleMCIndex"])
    det = det.sort_values("ev_id", kind="stable").reset_index(drop=True)

    events = read_tree(fastsim_file, "tree_event_char", ["ev_id", "is_ev_rej"])
    n_events = int((events["is_ev_rej"] == 0).sum())

    if len(truth["run_number"].unique()) > 1:
        sys.exit("fastsim_make_rms.py assumes one run_number per file")

    t_rows, d_rows = split_by_event(truth), split_by_event(det)
    t_pt, t_eta, t_phi = (truth[c].to_numpy() for c in ("ParticlePt", "ParticleEta", "ParticlePhi"))
    t_pid, t_lab = truth["ParticlePID"].to_numpy().astype(np.int64), truth["label"].to_numpy()
    d_pt, d_eta, d_phi = (det[c].to_numpy() for c in ("ParticlePt", "ParticleEta", "ParticlePhi"))
    d_lab = det["ParticleMCIndex"].to_numpy().astype(np.int64)

    jet_def = fastjet.JetDefinition(fastjet.antikt_algorithm, afj.JET_R)

    fields = ["event", "level", "jet_index", "jet_pt", "jet_eta", "jet_phi", "nconst",
              "const_pt", "const_eta", "const_phi", "const_pdg", "is_matched", "match_index",
              "match_pt", "match_dr", "mc_weight", "mc_pThat", "const_label", "const_charge"]
    rows = {k: [] for k in fields}

    def add_row(ev, level, jidx, jet, matched, midx, mpt, mdr, pthat):
        for k, v in (("event", ev), ("level", level), ("jet_index", jidx), ("jet_pt", jet["pt"]),
                     ("jet_eta", jet["eta"]), ("jet_phi", jet["phi"]), ("nconst", jet["nconst"]),
                     ("const_pt", jet["const_pt"]), ("const_eta", jet["const_eta"]),
                     ("const_phi", jet["const_phi"]), ("const_pdg", jet["const_pdg"]),
                     ("is_matched", matched), ("match_index", midx), ("match_pt", mpt),
                     ("match_dr", mdr), ("mc_weight", weight), ("mc_pThat", pthat),
                     ("const_label", jet["const_label"]), ("const_charge", jet["const_charge"])):
            rows[k].append(v)

    n_pthat_rejected = n_no_pthat = n_bad_label = 0
    for ev, (a, b) in t_rows.items():
        # truth: all particles of the event, label = index within the event
        lab_all = t_lab[a:b]
        pdg_by_label = {int(l): int(p) for l, p in zip(lab_all, t_pid[a:b])}
        charge_by_label = {l: afj.pdg_to_charge(p) for l, p in pdg_by_label.items()}

        pm = (t_pt[a:b] >= 0.15) & (np.abs(t_eta[a:b]) <= 0.9)
        p_pt, p_eta, p_phi, p_lab = t_pt[a:b][pm], t_eta[a:b][pm], t_phi[a:b][pm], lab_all[pm]

        # fast-sim tracks (eta cut already applied by eff_smear; pT cut after smearing)
        if ev in d_rows:
            c, d = d_rows[ev]
            dm = (d_pt[c:d] >= 0.15) & (np.abs(d_eta[c:d]) <= 0.9)
            q_pt, q_eta, q_phi, q_lab = d_pt[c:d][dm], d_eta[c:d][dm], d_phi[c:d][dm], d_lab[c:d][dm]
        else:
            q_pt = q_eta = q_phi = np.zeros(0)
            q_lab = np.zeros(0, dtype=np.int64)
        n_bad_label += int(np.sum(~np.isin(q_lab, lab_all)))

        det_jets = afj.cluster_jets(q_pt, q_eta, q_phi, q_lab, pdg=pdg_by_label, charge=charge_by_label,
                                    jet_def=jet_def, pt_min=afj.JET_PT_MIN, eta_max=afj.JET_ETA_MAX)
        part_jets = afj.cluster_jets(p_pt, p_eta, p_phi, p_lab, pdg=pdg_by_label, charge=charge_by_label,
                                     jet_def=jet_def, pt_min=afj.JET_PT_MIN, eta_max=afj.JET_ETA_MAX)

        # pT-hat outlier rejection (event level, before high-pT-track removal), as in anchmc_find_jets.py
        pthat = -1.0
        if pthat_by_event is not None:
            pthat = float(pthat_by_event.get(ev, -1.0))
            if pthat <= 0:
                n_no_pthat += 1
        all_jet_pts = [j["pt"] for j in det_jets] + [j["pt"] for j in part_jets]
        if pthat > 0 and all_jet_pts and max(all_jet_pts) / pthat > pthat_outlier_factor:
            n_pthat_rejected += 1
            continue

        det_jets = afj.remove_hightrackjets(det_jets)
        matches = afj.match_jets(det_jets, part_jets, afj.MATCH_DR_MAX)
        det_to_part = dict(matches)
        part_to_det = {ip: idd for idd, ip in matches}

        for idd, dj in enumerate(det_jets):
            if idd in det_to_part:
                pj = part_jets[det_to_part[idd]]
                add_row(ev, "det", idd, dj, True, det_to_part[idd], pj["pt"],
                        afj.delta_r(dj["eta"], dj["phi"], pj["eta"], pj["phi"]), pthat)
            else:
                add_row(ev, "det", idd, dj, False, -1, -1.0, -1.0, pthat)
        for ip, pj in enumerate(part_jets):
            if ip in part_to_det:
                dj = det_jets[part_to_det[ip]]
                add_row(ev, "part", ip, pj, True, part_to_det[ip], dj["pt"],
                        afj.delta_r(dj["eta"], dj["phi"], pj["eta"], pj["phi"]), pthat)
            else:
                add_row(ev, "part", ip, pj, False, -1, -1.0, -1.0, pthat)

    if n_bad_label:
        print(f"WARNING: {n_bad_label} fast-sim tracks have a ParticleMCIndex not found in their truth event")
    if n_no_pthat:
        print(f"WARNING: no pT-hat found for {n_no_pthat} events (outlier rejection skipped for them)")
    print(f"{n_events} events, {len(t_rows)} with particles; {n_pthat_rejected} rejected as pT-hat outliers; "
          f"{len(rows['event'])} jets")

    jets = ak.Array({
        "event":        np.asarray(rows["event"], dtype=np.int64),
        "level":        rows["level"],
        "jet_index":    np.asarray(rows["jet_index"], dtype=np.int32),
        "jet_pt":       np.asarray(rows["jet_pt"], dtype=np.float32),
        "jet_eta":      np.asarray(rows["jet_eta"], dtype=np.float32),
        "jet_phi":      np.asarray(rows["jet_phi"], dtype=np.float32),
        "nconst":       np.asarray(rows["nconst"], dtype=np.int32),
        "const_pt":     ak.Array(rows["const_pt"]),
        "const_eta":    ak.Array(rows["const_eta"]),
        "const_phi":    ak.Array(rows["const_phi"]),
        "const_pdg":    ak.Array(rows["const_pdg"]),
        "is_matched":   np.asarray(rows["is_matched"], dtype=bool),
        "match_index":  np.asarray(rows["match_index"], dtype=np.int32),
        "match_pt":     np.asarray(rows["match_pt"], dtype=np.float32),
        "match_dr":     np.asarray(rows["match_dr"], dtype=np.float32),
        "mc_weight":    np.asarray(rows["mc_weight"], dtype=np.float64),
        "mc_pThat":     np.asarray(rows["mc_pThat"], dtype=np.float32),
        "const_label":  ak.Array(rows["const_label"]),
        "const_charge": ak.values_astype(ak.Array(rows["const_charge"]), np.int8),
    })
    return jets, n_events


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="AnalysisResultsFastSim.root (from eff_smear_run3.py --ENC)")
    ap.add_argument("-o", "--output", default="response.root",
                    help="output ROOT file base name (make_rms_etc.py appends the z_cut tag)")
    ap.add_argument("--gen-file", default="",
                    help="AnalysisResultsGen.root of the same events (for pT-hat outlier rejection)")
    ap.add_argument("--weight", type=float, default=1.0,
                    help="per-event weight for this file, e.g. the pT-hat bin scale factor sigma/N")
    ap.add_argument("--pthat-outlier-factor", type=float, default=4.0,
                    help="reject events with max(pt_jet) / pT-hat > this value")
    ap.add_argument("--parquet", default="",
                    help="optionally also write the per-jet table (same format as anchmc_find_jets.py)")
    args, rm_args = ap.parse_known_args()

    pthat_by_event = None
    if args.gen_file:
        pthat_by_event = read_pthat(args.gen_file)
    else:
        print("WARNING: no --gen-file given: pT-hat outlier rejection is skipped")

    jets, n_events = find_jets(args.input, args.weight, pthat_by_event, args.pthat_outlier_factor)

    if args.parquet:
        ak.to_parquet(jets, args.parquet)
        print(f"Wrote {len(jets)} jets to {args.parquet}")

    make_rms_etc.main(argv=[args.input, "-o", args.output] + rm_args, jets=jets, n_events=n_events)


if __name__ == "__main__":
    main()
