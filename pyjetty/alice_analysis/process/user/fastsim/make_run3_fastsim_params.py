#!/usr/bin/env python3
"""
Extract Run 3 fast-simulation parameters (tracking efficiency and track pT
resolution) from the anchored Run 3 MC (LHC26c5 BerkeleyTrees), for use with
eff_smear_run3.py (the Run 3 drop-in for eff_smear.py).

Definitions (same track selection as anchmc_find_jets.py):
  * generator particle: stored MC particle with pT >= 0.15 GeV, |eta| <= 0.9
  * reconstructed:      at least one track with pT >= 0.15, |eta| <= 0.9,
                        global-track bit set, whose MC label is that particle
  * efficiency(pT_gen)  = reconstructed / generator particles, inclusive and
                          per species (pi, K, p, e/mu, other)
  * resolution: (pT_det - pT_gen)/pT_gen vs pT_gen for every selected track
                matched to a stored MC particle; per pT_gen bin, sigma from a
                Gaussian fit to the core and the RMS (|rel| < 0.5) are stored

Weighted with mc_weight by default (--unweighted to turn off). At fixed
track pT the Run 3 efficiency depends on the event pT-hat (tracks in the dense
cores of high-pT jets are lost more often): e.g. for 20-40 GeV tracks it is
~0.77 in pT-hat 20-40 events but ~0.60 for pT-hat > 160. The unweighted MC is
dominated by high-pT-hat events, so only the weighted average reproduces the
physical (cross-section) mix. A pT-only map cannot describe this environment
dependence; it is a limitation of the fast simulation.

Output ROOT file contents:
  eff_<species>_num/den (TH1D), eff_<species> (TH1D, the ratio)
  h2_rel_vs_pt          (TH2D) pT_gen vs (pT_det - pT_gen)/pT_gen
  sigma_rel_core        (TGraphErrors) Gaussian-core sigma/pT vs pT
  sigma_rel_rms         (TGraphErrors) RMS sigma/pT vs pT
  sigma_rel_core_fit, sigma_rel_rms_fit (TF1) sqrt(a^2 + (b*pT)^2) fits for
                        pT > 1 GeV, for reference only (they overshoot the
                        measured points at high pT; eff_smear_run3.py instead
                        scales the last measured sigma/pT proportionally to pT)

Usage:
  python make_run3_fastsim_params.py --filelist <list> --nfiles 200 -o run3_fastsim_params_LHC26c5.root
"""

import argparse
import array
import sys
import time

import numpy as np
import uproot
import awkward as ak
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.SetDefaultSumw2()

GLOBAL_TRACK_BIT = 1
PT_MIN, ETA_MAX = 0.15, 0.9

# species classes (by |PDG|); "other" = charged strange baryons (Sigma, Xi,
# Omega), which decay before tracking and have ~0 efficiency
SPECIES = {
    "pi":    [211],
    "K":     [321],
    "p":     [2212],
    "emu":   [11, 13],
    "other": None,            # everything else
}

PT_BINS = np.concatenate([
    np.arange(0.15, 1.0, 0.05), np.arange(1.0, 3.0, 0.1), np.arange(3.0, 10.0, 0.5),
    np.arange(10.0, 20.0, 1.0), np.arange(20.0, 50.0, 5.0), np.arange(50.0, 100.0, 10.0),
    [100.0, 150.0, 200.0]])
REL_NBINS, REL_MIN, REL_MAX = 2000, -1.0, 1.0


def fill(h, x, w, y=None):
    """FillN from numpy arrays with weights w."""
    if len(x) == 0:
        return
    x = np.ascontiguousarray(x, dtype=np.float64)
    w = np.ascontiguousarray(w, dtype=np.float64)
    if y is None:
        h.FillN(len(x), x, w)
    else:
        h.FillN(len(x), x, np.ascontiguousarray(y, dtype=np.float64), w)


def species_index(abs_pdg):
    out = np.full(len(abs_pdg), len(SPECIES) - 1, dtype=np.int32)   # default "other"
    for i, (name, codes) in enumerate(SPECIES.items()):
        if codes is not None:
            out[np.isin(abs_pdg, codes)] = i
    return out


def event_keys(jagged, values):
    """Unique per-(event, value) int64 key; sorted if values are sorted per event."""
    ev = ak.flatten(ak.broadcast_arrays(ak.local_index(jagged, axis=0), jagged)[0])
    return ak.to_numpy(ev).astype(np.int64) * (1 << 32) + ak.to_numpy(ak.flatten(values)).astype(np.int64)


def process_file(path, h_num, h_den, h2, weighted=True):
    t = uproot.open(path)["eventTree"]
    a = t.arrays(["track_data_pt", "track_data_eta", "track_data_mclabel", "track_data_tracksel",
                  "mc_particle_partID", "mc_particle_pt", "mc_particle_eta", "mc_particle_pdgcode",
                  "mc_weight"])
    if len(a) == 0:
        return 0, 0, 0

    # MC particles: keys (sorted: events ascending, partID ascending per event)
    key_p = event_keys(a.mc_particle_partID, a.mc_particle_partID)
    if np.any(np.diff(key_p) <= 0):
        order = np.argsort(key_p, kind="stable")
    else:
        order = None
    p_pt = ak.to_numpy(ak.flatten(a.mc_particle_pt))
    p_eta = ak.to_numpy(ak.flatten(a.mc_particle_eta))
    p_sp = species_index(np.abs(ak.to_numpy(ak.flatten(a.mc_particle_pdgcode))))
    if weighted:
        p_w = ak.to_numpy(ak.flatten(ak.broadcast_arrays(a.mc_weight, a.mc_particle_pt)[0])).astype(np.float64)
    else:
        p_w = np.ones(len(p_pt))
    if order is not None:
        key_p, p_pt, p_eta, p_sp, p_w = key_p[order], p_pt[order], p_eta[order], p_sp[order], p_w[order]

    # selected tracks
    sel = ((a.track_data_pt >= PT_MIN) & (abs(a.track_data_eta) <= ETA_MAX)
           & ((a.track_data_tracksel & (1 << GLOBAL_TRACK_BIT)) != 0))
    key_t = event_keys(a.track_data_mclabel[sel], a.track_data_mclabel[sel])
    t_pt = ak.to_numpy(ak.flatten(a.track_data_pt[sel]))

    idx = np.searchsorted(key_p, key_t)
    ok = idx < len(key_p)
    ok[ok] = key_p[idx[ok]] == key_t[ok]

    found = np.zeros(len(key_p), dtype=bool)
    found[idx[ok]] = True                       # >= 1 track (split tracks counted once)

    acc = (p_pt >= PT_MIN) & (np.abs(p_eta) <= ETA_MAX)
    for i, name in enumerate(SPECIES):
        m = acc & (p_sp == i)
        fill(h_den[name], p_pt[m], p_w[m])
        fill(h_num[name], p_pt[m & found], p_w[m & found])

    # resolution: every matched selected track (generator particle in acceptance)
    g_pt = p_pt[idx[ok]]
    g_w = p_w[idx[ok]]
    g_acc = acc[idx[ok]]
    rel = (t_pt[ok] - g_pt) / g_pt
    fill(h2, g_pt[g_acc], g_w[g_acc], rel[g_acc])

    return len(a), int(ok.sum()), len(key_t)


def sigma_graphs(h2, min_eff_entries=300):
    """Per pT bin: Gaussian-core sigma (iterative fit in +-2 sigma) and RMS (|rel|<0.5)."""
    g_core, g_rms = ROOT.TGraphErrors(), ROOT.TGraphErrors()
    g_core.SetName("sigma_rel_core"); g_core.SetTitle("Gaussian-core #sigma(p_{T})/p_{T};p_{T}^{gen} (GeV);#sigma/p_{T}")
    g_rms.SetName("sigma_rel_rms");   g_rms.SetTitle("RMS #sigma(p_{T})/p_{T} (|rel|<0.5);p_{T}^{gen} (GeV);#sigma/p_{T}")
    for ib in range(1, h2.GetNbinsX() + 1):
        proj = h2.ProjectionY(f"_py{ib}", ib, ib)
        if proj.GetEffectiveEntries() < min_eff_entries:   # weighted histogram
            continue
        pt = h2.GetXaxis().GetBinCenter(ib)
        ex = h2.GetXaxis().GetBinWidth(ib) / 2

        proj.GetXaxis().SetRangeUser(-0.5, 0.5)
        rms, rms_err = proj.GetRMS(), proj.GetRMSError()

        # iterative Gaussian fit to the core
        mean, sig = proj.GetMean(), max(proj.GetRMS(), 1e-3)
        res = None
        for _ in range(3):
            f = ROOT.TF1("_g", "gaus", mean - 2 * sig, mean + 2 * sig)
            res = proj.Fit(f, "QNRS")
            if int(res) != 0:
                break
            mean, sig = f.GetParameter(1), abs(f.GetParameter(2))
        if res is None or int(res) != 0:
            continue
        n = g_core.GetN()
        g_core.SetPoint(n, pt, sig); g_core.SetPointError(n, ex, f.GetParError(2))
        n = g_rms.GetN()
        g_rms.SetPoint(n, pt, rms); g_rms.SetPointError(n, ex, rms_err)
    return g_core, g_rms


def resolution_fit(g, name):
    """sigma/pT = sqrt(a^2 + (b*pT)^2), fitted for pT > 1 GeV (extrapolation)."""
    f = ROOT.TF1(name, "sqrt([0]*[0] + [1]*[1]*x*x)", 1.0, 1000.0)
    f.SetParameters(0.01, 0.002)
    g.Fit(f, "QNR")
    return f


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--filelist", default="/global/cfs/cdirs/alice/blianggi/mypyjetty/jse/LHC24ppRefMC_filelist.txt")
    ap.add_argument("--nfiles", type=int, default=200, help="number of files to use (-1 = all)")
    ap.add_argument("--stride", type=int, default=0,
                    help="take every N-th file of the list (default: spread --nfiles over the whole list)")
    ap.add_argument("-o", "--output", default="run3_fastsim_params_LHC26c5.root")
    ap.add_argument("--unweighted", action="store_true",
                    help="ignore mc_weight (NOT recommended, see the docstring)")
    args = ap.parse_args()

    files = [l.strip() for l in open(args.filelist) if l.strip()]
    if args.nfiles > 0 and args.nfiles < len(files):
        stride = args.stride if args.stride > 0 else len(files) // args.nfiles
        files = files[::stride][:args.nfiles]
    print(f"Using {len(files)} files")

    edges = array.array("d", PT_BINS)
    h_num = {s: ROOT.TH1D(f"eff_{s}_num", f"reconstructed {s};p_{{T}}^{{gen}} (GeV);counts", len(PT_BINS) - 1, edges) for s in SPECIES}
    h_den = {s: ROOT.TH1D(f"eff_{s}_den", f"generated {s};p_{{T}}^{{gen}} (GeV);counts", len(PT_BINS) - 1, edges) for s in SPECIES}
    h2 = ROOT.TH2D("h2_rel_vs_pt", "track p_{T} resolution;p_{T}^{gen} (GeV);(p_{T}^{det}-p_{T}^{gen})/p_{T}^{gen}",
                   len(PT_BINS) - 1, edges, REL_NBINS, REL_MIN, REL_MAX)

    t0 = time.time()
    n_ev = n_match = n_trk = 0
    for i, f in enumerate(files):
        try:
            ne, nm, nt = process_file(f, h_num, h_den, h2, weighted=not args.unweighted)
        except Exception as e:                 # skip unreadable files, but report them
            print(f"  skipping {f}: {e}")
            continue
        n_ev += ne; n_match += nm; n_trk += nt
        if (i + 1) % 10 == 0 or i == len(files) - 1:
            print(f"  {i + 1}/{len(files)} files, {n_ev} events, {time.time() - t0:.0f} s", flush=True)
    print(f"{n_ev} events; {n_match}/{n_trk} = {n_match / max(n_trk, 1):.3f} of selected tracks "
          f"matched to a stored MC particle (the rest, e.g. secondaries, are not modelled by the fast sim)")

    # inclusive = sum of species
    h_num["all"] = h_num["pi"].Clone("eff_all_num"); h_den["all"] = h_den["pi"].Clone("eff_all_den")
    h_num["all"].SetTitle("reconstructed (all species)"); h_den["all"].SetTitle("generated (all species)")
    for s in list(SPECIES)[1:]:
        h_num["all"].Add(h_num[s]); h_den["all"].Add(h_den[s])

    fout = ROOT.TFile(args.output, "RECREATE")
    for s in h_num:
        eff = h_num[s].Clone(f"eff_{s}")
        eff.SetTitle(f"Run 3 tracking efficiency ({s});p_{{T}}^{{gen}} (GeV);efficiency")
        eff.Divide(h_num[s], h_den[s], 1, 1, "B")
        h_num[s].Write(); h_den[s].Write(); eff.Write()
    h2.Write()
    g_core, g_rms = sigma_graphs(h2)
    g_core.Write(); g_rms.Write()
    resolution_fit(g_core, "sigma_rel_core_fit").Write()
    resolution_fit(g_rms, "sigma_rel_rms_fit").Write()
    ROOT.TNamed("source", f"{args.filelist}: {len(files)} files, {n_ev} events, "
                          f"{'unweighted' if args.unweighted else 'mc_weight-weighted'}").Write()
    fout.Close()
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
