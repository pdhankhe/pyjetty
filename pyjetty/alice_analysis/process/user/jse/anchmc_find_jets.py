#!/usr/bin/env python3
"""
Read eventTree from a ROOT file, cluster detector-level and particle-level
anti-kt R=0.4 jets, match them, apply pT/pThat outlier rejection, save
histograms to a ROOT file, and save a per-jet table (with constituents)
to a Parquet file.

Dependencies:
    pip install uproot awkward numpy fastjet pyarrow
"""

import argparse
import os
import numpy as np
import uproot
import awkward as ak
import fastjet
import ROOT
import pyarrow as pa
import pyarrow.parquet as pq

from run_polarity import run_number_from_path

ROOT.gROOT.SetBatch(True)
ROOT.TH1.SetDefaultSumw2()
ROOT.TH2.SetDefaultSumw2()


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
JET_R = 0.4
JET_ETA_MAX = 0.9 - JET_R          # fiducial jet |eta| acceptance
JET_PT_MIN = 8.0                   # minimum jet pt to keep (GeV) -- tune as needed
MATCH_DR_MAX = 0.6 * JET_R         # geometric matching radius (dR)
HIGH_TRACK_PT = 100.0              # remove det jets containing a track above this (GeV)

PION_MASS = 0.13957                # assumed constituent mass

# ---------------------------------------------------------------------------
# Systematic variations
# ---------------------------------------------------------------------------
# "trkeff": random track rejection with a pT-dependent cutoff probability.
# A track is rejected if u < p_rej(pt), u ~ U(0,1). Probabilities are the
# tracking efficiency uncertainties in each pT bin (GeV).
TRKEFF_PT_EDGES = np.array([0.15, 1.6, 2.5, 10.0, 20.0, 25.0, 30.0, 40.0,
                            50.0, 70.0, 100.0])
TRKEFF_REJ_PROB = np.array([0.015, 0.02, 0.015, 0.02, 0.025, 0.03, 0.04,
                            0.055, 0.12, 0.145])

VARIATIONS = ["base", "trkeff"]


def track_syst_keep_mask(pt, variation, rng):
    """Return a boolean keep-mask for detector tracks under a systematic
    variation. 'base' keeps everything; 'trkeff' randomly rejects tracks
    with pT-dependent probability TRKEFF_REJ_PROB."""
    if variation == "base":
        return np.ones(len(pt), dtype=bool)
    if variation == "trkeff":
        idx = np.digitize(pt, TRKEFF_PT_EDGES) - 1
        # tracks below 0.15 GeV are already cut by the selection mask;
        # tracks above 100 GeV use the last bin's probability
        idx = np.clip(idx, 0, len(TRKEFF_REJ_PROB) - 1)
        return rng.random(len(pt)) >= TRKEFF_REJ_PROB[idx]
    raise ValueError(f"unknown variation: {variation}")


# ---------------------------------------------------------------------------
# Charge from PDG code
# ---------------------------------------------------------------------------
_PDG_DB = ROOT.TDatabasePDG.Instance()
_PDG_CHARGE_CACHE = {}


def pdg_to_charge(pdg):
    """Electric charge (units of e) for a PDG code, or None if unknown.
    Detector tracks take the charge of their MC-matched generator particle
    (charge mis-identification is neglected)."""
    pdg = int(pdg)
    if pdg in _PDG_CHARGE_CACHE:
        return _PDG_CHARGE_CACHE[pdg]
    q = None
    part = _PDG_DB.GetParticle(pdg) if pdg != 0 else None
    if part:
        q = int(round(part.Charge() / 3.0))      # TDatabasePDG stores charge in |e|/3
    elif abs(pdg) >= 1000000000:
        # nucleus code 10LZZZAAAI: Z = ZZZ
        q = ((abs(pdg) // 10000) % 1000) * (1 if pdg > 0 else -1)
    _PDG_CHARGE_CACHE[pdg] = q
    return q


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def make_pseudojets(pt, eta, phi, label, mass=PION_MASS):
    """Build PseudoJets from (pt, eta, phi) with a pion mass hypothesis.
    `label` is stored in user_index so it survives clustering (cluster_jets
    passes the track's position in the input arrays and maps it back to the
    MC label / charge afterwards)."""
    pjets = []
    for i in range(len(pt)):
        # FIX 1: build the four-vector from PSEUDOrapidity.
        # reset_PtYPhiM expects RAPIDITY (y), and y != eta for massive particles.
        pt_i, eta_i, phi_i = float(pt[i]), float(eta[i]), float(phi[i])
        px = pt_i * np.cos(phi_i)
        py = pt_i * np.sin(phi_i)
        pz = pt_i * np.sinh(eta_i)
        e = np.sqrt(px * px + py * py + pz * pz + mass * mass)
        pj = fastjet.PseudoJet(float(px), float(py), float(pz), float(e))
        pj.set_user_index(int(label[i]))
        pjets.append(pj)
    return pjets


def cluster_jets(pt, eta, phi, label, pdg=None, charge=None, track_charge=None,
                 jet_def=None, pt_min=0, eta_max=1.0):
    """charge: optional dict label -> charge (int or None). Constituents whose
    label is not in it get charge None (null in parquet).
    track_charge: optional per-track charge array aligned with pt/eta/phi
    (used for detector tracks: reconstructed sign from track_sel). If given,
    it takes precedence over the label-based `charge` dict, so every track,
    including fakes/duplicate labels, gets its own reconstructed charge."""
    label_to_charge = charge if charge is not None else {}
    label = np.asarray(label)
    # cluster with user_index = position in the input arrays, so per-track
    # info (label, charge) can be looked up unambiguously afterwards
    consts = make_pseudojets(pt, eta, phi, np.arange(len(pt)))
    if len(consts) == 0:
        return []

    # FIX 2: build the label -> PDG lookup ONCE, not once per jet.
    if pdg is None:
        label_to_pdg = {}
    elif isinstance(pdg, dict):
        label_to_pdg = pdg
    else:
        label_to_pdg = {int(lab): int(p) for lab, p in zip(label, pdg)}

    cs = fastjet.ClusterSequence(consts, jet_def)
    jets = fastjet.sorted_by_pt(cs.inclusive_jets(pt_min))
    out = []
    for j in jets:
        j_eta = j.eta()
        if abs(j_eta) >= eta_max:
            continue
        cparts = j.constituents()
        const_idx = [c.user_index() for c in cparts]
        const_labels = [int(label[k]) for k in const_idx]
        const_pdgs = [label_to_pdg.get(lab, 0) for lab in const_labels]
        if track_charge is not None:
            const_charges = [int(track_charge[k]) for k in const_idx]
        else:
            const_charges = [label_to_charge.get(lab) for lab in const_labels]

        out.append({
            "pt": j.pt(), "eta": j_eta, "phi": j.phi_std(),
            "nconst": len(cparts),
            "const_pt":    [c.pt() for c in cparts],
            "const_eta":   [c.eta() for c in cparts],
            "const_phi":   [c.phi_std() for c in cparts],
            "const_pdg":   const_pdgs,
            "const_label": const_labels,
            "const_charge": const_charges,
        })
    return out


def remove_hightrackjets(jets_in, max_track_pt=HIGH_TRACK_PT):
    """Drop jets that contain any constituent with pt > max_track_pt."""
    return [j for j in jets_in if max(j["const_pt"], default=0.0) <= max_track_pt]


def delta_phi(phi1, phi2):
    dphi = phi1 - phi2
    while dphi > np.pi:
        dphi -= 2 * np.pi
    while dphi < -np.pi:
        dphi += 2 * np.pi
    return dphi


def delta_r(eta1, phi1, eta2, phi2):
    deta = eta1 - eta2
    dphi = delta_phi(phi1, phi2)
    return np.sqrt(deta * deta + dphi * dphi)


def match_jets(det_jets, part_jets, dr_max):
    """
    Greedy one-to-one dR matching, starting from highest-pT detector jets.
    Returns a list of (det_index, part_index) tuples.
    """
    matches = []
    used_part = set()
    for id_, det in enumerate(det_jets):
        best_idx = -1
        best_dr = dr_max
        for k, part in enumerate(part_jets):
            if k in used_part:
                continue
            dr = delta_r(det["eta"], det["phi"], part["eta"], part["phi"])
            if dr < best_dr:
                best_dr = dr
                best_idx = k
        if best_idx >= 0:
            used_part.add(best_idx)
            matches.append((id_, best_idx))
    return matches


# ---------------------------------------------------------------------------
# Histogram container
# ---------------------------------------------------------------------------
class Hist1D:
    def __init__(self, name, title, nbins, xlow, xhigh):
        self.name = name
        self.title = title
        self.nbins = nbins
        self.xlow = xlow
        self.xhigh = xhigh
        self.edges = np.linspace(xlow, xhigh, nbins + 1)
        self.counts = np.zeros(nbins, dtype=np.float64)
        self.sumw2 = np.zeros(nbins, dtype=np.float64)   # FIX 3: sum of weights^2

    def fill(self, value, weight=1.0):
        if value < self.xlow or value >= self.xhigh:
            return
        idx = int((value - self.xlow) / (self.xhigh - self.xlow) * self.nbins)
        if 0 <= idx < self.nbins:
            self.counts[idx] += weight
            self.sumw2[idx] += weight * weight           # FIX 3

    def fill_array(self, values, weight=1.0):
        for v in values:
            self.fill(v, weight)

    def to_root(self):
        """FIX 3: convert to a ROOT TH1D with correct errors sqrt(sum w^2)."""
        th = ROOT.TH1D(self.name, self.title, self.nbins, self.xlow, self.xhigh)
        for i in range(self.nbins):
            th.SetBinContent(i + 1, self.counts[i])
            th.SetBinError(i + 1, np.sqrt(self.sumw2[i]))
        return th


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input", help="input ROOT file containing eventTree")
    ap.add_argument("-o", "--output", default="jets_out.root",
                    help="output ROOT file (histograms)")
    ap.add_argument("-p", "--parquet", default="jets_out.parquet",
                    help="output Parquet file (per-jet table)")
    ap.add_argument("-t", "--tree", default="eventTree", help="tree name")
    ap.add_argument("-n", "--nevents", type=int, default=-1,
                    help="number of events to process (-1 = all)")
    ap.add_argument("--pthat-outlier-factor", type=float, default=4.0,
                    help="reject events with pt_jet / pThat > this value")
    ap.add_argument("--variation", default="base", choices=VARIATIONS,
                    help="systematic variation applied to detector-level inputs "
                         "(base = nominal analysis)")
    ap.add_argument("--seed", type=int, default=1,
                    help="RNG seed for stochastic variations (trkeff)")
    ap.add_argument("--run-number", type=int, default=None,
                    help="anchored run number, stored in the parquet (needed for the "
                         "field polarity of the dphi* pair cut). Default: taken from the "
                         "input path, e.g. .../LHC26c5/0/559423/14/BerkeleyTrees.root -> 559423")
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)

    # The MC tree has no run number: use the anchored run from the path
    run_number = args.run_number if args.run_number is not None else run_number_from_path(args.input)
    if run_number is None:
        print("Warning: could not determine the anchored run number from the input path; "
              "run_number = -1 (pass --run-number; needed for the dphi* pair cut)")
        run_number = -1
    print(f"Anchored run number: {run_number}")

    # Tag outputs with the variation so base and varied products never collide:
    #   jets_out.root            (base)
    #   jets_out_var-trkeff_s1.root
    if args.variation != "base":
        var_tag = f"_var-{args.variation}_s{args.seed}"
        for attr in ("output", "parquet"):
            base, ext = os.path.splitext(getattr(args, attr))
            setattr(args, attr, f"{base}{var_tag}{ext or '.root'}")
        print(f"Systematic variation: {args.variation} (seed {args.seed})")
        print(f"Outputs: {args.output}, {args.parquet}")

    # -----------------------------------------------------------------------
    # Histograms
    # -----------------------------------------------------------------------
    TWO_PI = 2 * np.pi
    h = {
        "det_track_pt":  Hist1D("det_track_pt",  "Detector track p_{T};p_{T} (GeV);counts", 100, 0, 100),
        "det_track_eta": Hist1D("det_track_eta", "Detector track #eta;#eta;counts",         60, -1.5, 1.5),
        "det_track_phi": Hist1D("det_track_phi", "Detector track #phi;#phi;counts",         64, 0, TWO_PI),
        "mc_part_pt":    Hist1D("mc_part_pt",    "MC particle p_{T};p_{T} (GeV);counts",    100, 0, 100),
        "mc_part_eta":   Hist1D("mc_part_eta",   "MC particle #eta;#eta;counts",             60, -1.5, 1.5),
        "mc_part_phi":   Hist1D("mc_part_phi",   "MC particle #phi;#phi;counts",             64, 0, TWO_PI),
        "det_jet_pt":    Hist1D("det_jet_pt",    "Detector jet p_{T};p_{T} (GeV);counts",   100, 0, 200),
        "det_jet_eta":   Hist1D("det_jet_eta",   "Detector jet #eta;#eta;counts",            60, -1.0, 1.0),
        "det_jet_phi":   Hist1D("det_jet_phi",   "Detector jet #phi;#phi;counts",            64, -np.pi, np.pi),
        "part_jet_pt":   Hist1D("part_jet_pt",   "Particle jet p_{T};p_{T} (GeV);counts",   100, 0, 200),
        "part_jet_eta":  Hist1D("part_jet_eta",  "Particle jet #eta;#eta;counts",            60, -1.0, 1.0),
        "part_jet_phi":  Hist1D("part_jet_phi",  "Particle jet #phi;#phi;counts",            64, -np.pi, np.pi),
        "matched_det_pt":  Hist1D("matched_det_pt",  "Matched det jet p_{T};p_{T} (GeV);counts",  100, 0, 200),
        "matched_part_pt": Hist1D("matched_part_pt", "Matched part jet p_{T};p_{T} (GeV);counts", 100, 0, 200),
        "track_eff_num":   Hist1D("track_eff_num",   "Matched Tracks;p_{T}^{gen} (GeV);counts",  100, 0, 100),
        "track_eff_den":   Hist1D("track_eff_den",   "All MC Particles;p_{T}^{gen} (GeV);counts", 100, 0, 100),
        "det_const_pdg":   Hist1D("det_const_pdg",   "Det Jet Constituent |PDG|; |PDG|;counts",   2500, 0, 2500),
        "part_const_pdg":  Hist1D("part_const_pdg",  "Part Jet Constituent |PDG|; |PDG|;counts",  2500, 0, 2500),
        "leading_ratio":   Hist1D("leading_ratio",   "max p_{T,jet}/#hat{p}_{T} (before cut);ratio;counts", 100, 0, 10),  # FIX 6
    }
    resp_bins = np.linspace(0, 200, 101)
    n_resp = len(resp_bins) - 1
    resp = np.zeros((n_resp, n_resp), dtype=np.float64)
    resp_w2 = np.zeros((n_resp, n_resp), dtype=np.float64)   # FIX 3: errors for response

    # -----------------------------------------------------------------------
    # Parquet accumulator: one row per jet.
    # -----------------------------------------------------------------------
    rows = {
        "event": [], "level": [], "jet_index": [],
        "jet_pt": [], "jet_eta": [], "jet_phi": [], "nconst": [],
        "const_pt": [], "const_eta": [], "const_phi": [], "const_pdg": [],
        "is_matched": [], "match_index": [], "match_pt": [], "match_dr": [],
        "mc_weight": [], "mc_pThat": [], "const_label": [], "const_charge": [],
    }

    def add_jet_row(event, level, jidx, jet, is_matched,
                    match_index, match_pt, match_dr, weight, pthat):
        rows["event"].append(event)
        rows["level"].append(level)
        rows["jet_index"].append(jidx)
        rows["jet_pt"].append(jet["pt"])
        rows["jet_eta"].append(jet["eta"])
        rows["jet_phi"].append(jet["phi"])
        rows["nconst"].append(jet["nconst"])
        rows["const_pt"].append(jet["const_pt"])
        rows["const_eta"].append(jet["const_eta"])
        rows["const_phi"].append(jet["const_phi"])
        rows["const_pdg"].append(jet["const_pdg"])
        rows["is_matched"].append(is_matched)
        rows["match_index"].append(match_index)
        rows["match_pt"].append(match_pt)
        rows["match_dr"].append(match_dr)
        rows["mc_weight"].append(weight)
        rows["mc_pThat"].append(pthat)
        rows["const_label"].append(jet["const_label"])
        rows["const_charge"].append(jet["const_charge"])

    # -----------------------------------------------------------------------
    # anti-kt R=0.4
    # -----------------------------------------------------------------------
    jet_def = fastjet.JetDefinition(fastjet.antikt_algorithm, JET_R)

    branches = [
        "mc_weight", "mc_pThat", "event_selection",
        "track_data_pt", "track_data_eta", "track_data_phi",
        "track_data_mclabel", "track_data_tracksel",
        "mc_particle_pt", "mc_particle_eta", "mc_particle_phi",
        "mc_particle_partID", "mc_particle_pdgcode",
    ]

    SEL8_BIT = 0
    # track_data_tracksel follows O2Physics PWGJE JTrackSel: bit 0 = trackSign
    # (set if charge +1, clear if -1), bit 1 = globalTrack
    TRACK_SIGN_BIT = 0
    GLOBAL_TRACK_BIT = 1
    PTHAT_OUTLIER_FACTOR = args.pthat_outlier_factor   # already a float from argparse

    tree_path = f"{args.input}:{args.tree}"
    n_processed = 0
    n_sel8_rejected = 0      # FIX 5: separate counters
    n_pthat_rejected = 0
    n_accepted = 0

    for chunk in uproot.iterate(tree_path, branches, library="ak", step_size=10000):
        n_in_chunk = len(chunk["mc_pThat"])
        for ie in range(n_in_chunk):
            if args.nevents >= 0 and n_processed >= args.nevents:
                break

            weight = float(chunk["mc_weight"][ie])
            pthat = float(chunk["mc_pThat"][ie])

            # event selection (sel8)
            evsel = int(chunk["event_selection"][ie])
            if not (evsel & (1 << SEL8_BIT)):
                n_sel8_rejected += 1
                n_processed += 1
                continue

            # --- detector tracks with selection ---
            d_pt  = ak.to_numpy(chunk["track_data_pt"][ie])
            d_eta = ak.to_numpy(chunk["track_data_eta"][ie])
            d_phi = ak.to_numpy(chunk["track_data_phi"][ie])
            d_lab = ak.to_numpy(chunk["track_data_mclabel"][ie])
            d_sel = ak.to_numpy(chunk["track_data_tracksel"][ie]).astype(np.uint32)
            # reconstructed charge from the JE trackSign bit (bit 0), same as in data
            d_q   = ((d_sel & (1 << TRACK_SIGN_BIT)) != 0).astype(np.int8) * 2 - 1
            dmask = (d_pt >= 0.15) & (np.abs(d_eta) <= 0.9) & ((d_sel & (1 << GLOBAL_TRACK_BIT)) != 0)
            d_pt, d_eta, d_phi, d_lab, d_q = d_pt[dmask], d_eta[dmask], d_phi[dmask], d_lab[dmask], d_q[dmask]

            # --- systematic variation on detector-level tracks ---
            # (applied before jet reconstruction; MC particles untouched)
            keep = track_syst_keep_mask(d_pt, args.variation, rng)
            d_pt, d_eta, d_phi, d_lab, d_q = d_pt[keep], d_eta[keep], d_phi[keep], d_lab[keep], d_q[keep]

            # --- MC particles with selection ---
            p_pt  = ak.to_numpy(chunk["mc_particle_pt"][ie])
            p_eta = ak.to_numpy(chunk["mc_particle_eta"][ie])
            p_phi = ak.to_numpy(chunk["mc_particle_phi"][ie])
            p_id  = ak.to_numpy(chunk["mc_particle_partID"][ie])
            p_pdg = ak.to_numpy(chunk["mc_particle_pdgcode"][ie])

            # label -> charge (from PDG) from ALL MC particles, used for the
            # particle-level jets. Detector jets use the reconstructed sign d_q.
            charge_by_label = {int(pid): pdg_to_charge(pdg_val) for pid, pdg_val in zip(p_id, p_pdg)}

            pmask = (p_pt >= 0.15) & (np.abs(p_eta) <= 0.9)
            p_pt, p_eta, p_phi, p_id, p_pdg = p_pt[pmask], p_eta[pmask], p_phi[pmask], p_id[pmask], p_pdg[pmask]

            # label -> PDG code, with plain Python ints as keys
            particle_pdg_map = {int(pid): int(pdg_val) for pid, pdg_val in zip(p_id, p_pdg)}

            det_jets  = cluster_jets(d_pt, d_eta, d_phi, d_lab, pdg=particle_pdg_map,
                                     track_charge=d_q,
                                     jet_def=jet_def, pt_min=JET_PT_MIN, eta_max=JET_ETA_MAX)
            part_jets = cluster_jets(p_pt, p_eta, p_phi, p_id, pdg=p_pdg,
                                     charge=charge_by_label, jet_def=jet_def, pt_min=JET_PT_MIN, eta_max=JET_ETA_MAX)

            # ---- pt,jet / pThat outlier rejection (event-level veto) ----
            # Uses ALL jets, before the high-pt-track removal, so outliers can't hide.
            all_jet_pts = [j["pt"] for j in det_jets] + [j["pt"] for j in part_jets]
            if pthat > 0 and len(all_jet_pts) > 0:
                ratio = max(all_jet_pts) / pthat
                h["leading_ratio"].fill(ratio, weight)          # FIX 6: monitor the cut
                if ratio > PTHAT_OUTLIER_FACTOR:
                    n_pthat_rejected += 1
                    n_processed += 1
                    continue

            # Remove detector jets containing a track above HIGH_TRACK_PT
            det_jets = remove_hightrackjets(det_jets)

            # ---- Single track efficiency ----
            # FIX 4: fill numerator AND denominator with the GENERATOR-level pT,
            # and count each MC particle at most once (set() removes split tracks).
            pt_by_label = {int(lab): float(pt) for lab, pt in zip(p_id, p_pt)}
            for lab in set(int(l) for l in d_lab):
                if lab in pt_by_label:
                    h["track_eff_num"].fill(pt_by_label[lab], weight)
            h["track_eff_den"].fill_array(p_pt, weight)

            # ---- constituent histograms ----
            h["det_track_pt"].fill_array(d_pt, weight)
            h["det_track_eta"].fill_array(d_eta, weight)
            h["det_track_phi"].fill_array(np.mod(d_phi, TWO_PI), weight)   # FIX 7: wrap into [0, 2pi)
            h["mc_part_pt"].fill_array(p_pt, weight)
            h["mc_part_eta"].fill_array(p_eta, weight)
            h["mc_part_phi"].fill_array(np.mod(p_phi, TWO_PI), weight)     # FIX 7

            # ---- jet histograms ----
            for j in det_jets:
                h["det_jet_pt"].fill(j["pt"], weight)
                h["det_jet_eta"].fill(j["eta"], weight)
                h["det_jet_phi"].fill(j["phi"], weight)
                h["det_const_pdg"].fill_array([abs(p) for p in j["const_pdg"]], weight)
            for j in part_jets:
                h["part_jet_pt"].fill(j["pt"], weight)
                h["part_jet_eta"].fill(j["eta"], weight)
                h["part_jet_phi"].fill(j["phi"], weight)
                h["part_const_pdg"].fill_array([abs(p) for p in j["const_pdg"]], weight)

            # ---- matching ----
            matches = match_jets(det_jets, part_jets, MATCH_DR_MAX)
            det_to_part = {}
            part_to_det = {}
            for id_, ip_ in matches:
                det_to_part[id_] = ip_
                part_to_det[ip_] = id_
                det, part = det_jets[id_], part_jets[ip_]
                h["matched_det_pt"].fill(det["pt"], weight)
                h["matched_part_pt"].fill(part["pt"], weight)
                ix = np.searchsorted(resp_bins, part["pt"], side="right") - 1
                iy = np.searchsorted(resp_bins, det["pt"], side="right") - 1
                if 0 <= ix < n_resp and 0 <= iy < n_resp:
                    resp[ix, iy] += weight
                    resp_w2[ix, iy] += weight * weight           # FIX 3

            # ---- fill parquet rows: detector jets ----
            for id_, det in enumerate(det_jets):
                if id_ in det_to_part:
                    ip_ = det_to_part[id_]
                    part = part_jets[ip_]
                    dr = delta_r(det["eta"], det["phi"], part["eta"], part["phi"])
                    add_jet_row(n_processed, "det", id_, det, True,
                                ip_, part["pt"], dr, weight, pthat)
                else:
                    add_jet_row(n_processed, "det", id_, det, False,
                                -1, -1.0, -1.0, weight, pthat)

            # ---- fill parquet rows: particle jets ----
            for ip_, part in enumerate(part_jets):
                if ip_ in part_to_det:
                    id_ = part_to_det[ip_]
                    det = det_jets[id_]
                    dr = delta_r(det["eta"], det["phi"], part["eta"], part["phi"])
                    add_jet_row(n_processed, "part", ip_, part, True,
                                id_, det["pt"], dr, weight, pthat)
                else:
                    add_jet_row(n_processed, "part", ip_, part, False,
                                -1, -1.0, -1.0, weight, pthat)

            n_accepted += 1
            n_processed += 1

        if args.nevents >= 0 and n_processed >= args.nevents:
            break

    # FIX 5: clearer summary
    print(f"Read {n_processed} events: "
          f"{n_sel8_rejected} failed sel8, "
          f"{n_pthat_rejected} rejected as pThat outliers, "
          f"{n_accepted} accepted.")

    # -----------------------------------------------------------------------
    # Write histograms with ROOT so errors are sqrt(sum of w^2)   (FIX 3)
    # -----------------------------------------------------------------------
    fout = ROOT.TFile(args.output, "RECREATE")
    ROOT.TParameter("int")("syst_seed", args.seed).Write()
    ROOT.TParameter("double")("pthat_outlier_factor", args.pthat_outlier_factor).Write()
    ROOT.TNamed("syst_variation", args.variation).Write()
    for hist in h.values():
        hist.to_root().Write()

    th2 = ROOT.TH2D("response_jetpt_part_vs_det",
                    "Response;p_{T}^{part} (GeV);p_{T}^{det} (GeV)",
                    n_resp, resp_bins[0], resp_bins[-1],
                    n_resp, resp_bins[0], resp_bins[-1])
    for ix in range(n_resp):
        for iy in range(n_resp):
            th2.SetBinContent(ix + 1, iy + 1, resp[ix, iy])
            th2.SetBinError(ix + 1, iy + 1, np.sqrt(resp_w2[ix, iy]))
    th2.Write()
    fout.Close()
    print(f"Wrote histograms to {args.output}")

    # -----------------------------------------------------------------------
    # Write per-jet table to Parquet.
    # -----------------------------------------------------------------------
    jets_ak = ak.Array({
        "event":       np.asarray(rows["event"], dtype=np.int64),
        "level":       rows["level"],
        "jet_index":   np.asarray(rows["jet_index"], dtype=np.int32),
        "jet_pt":      np.asarray(rows["jet_pt"], dtype=np.float32),
        "jet_eta":     np.asarray(rows["jet_eta"], dtype=np.float32),
        "jet_phi":     np.asarray(rows["jet_phi"], dtype=np.float32),
        "nconst":      np.asarray(rows["nconst"], dtype=np.int32),
        "const_pt":    ak.Array(rows["const_pt"]),
        "const_eta":   ak.Array(rows["const_eta"]),
        "const_phi":   ak.Array(rows["const_phi"]),
        "const_pdg":   ak.Array(rows["const_pdg"]),
        "is_matched":  np.asarray(rows["is_matched"], dtype=bool),
        "match_index": np.asarray(rows["match_index"], dtype=np.int32),
        "match_pt":    np.asarray(rows["match_pt"], dtype=np.float32),
        "match_dr":    np.asarray(rows["match_dr"], dtype=np.float32),
        "mc_weight":   np.asarray(rows["mc_weight"], dtype=np.float64),
        "mc_pThat":    np.asarray(rows["mc_pThat"], dtype=np.float32),
        "const_label": ak.Array(rows["const_label"]),
        # int8: det = reconstructed sign (track_sel bit 0); part = PDG charge
        # (null only for particles with an unknown PDG code)
        "const_charge": ak.values_astype(ak.Array(rows["const_charge"]), np.int8),
        # anchored run (same for all jets of the file); -1 if unknown
        "run_number":  np.full(len(rows["event"]), run_number, dtype=np.int32),
    })

    arrow_table = ak.to_arrow_table(jets_ak)
    pq.write_table(arrow_table, args.parquet)
    print(f"Wrote {len(jets_ak)} jets to {args.parquet}")


if __name__ == "__main__":
    main()