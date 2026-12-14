#!/usr/bin/env python3
"""
Systematic comparison: relative difference of unfolded distributions.

Takes the unfolded base file (nominal RM) and one or more unfolded
systematic-variation files (e.g. tracking-efficiency RMs, one per seed),
and writes per-bin relative differences

    syst(bin) = (var(bin) - base(bin)) / base(bin)

for every histogram found in both files. With multiple variation files
(seeds) it additionally writes the per-bin RMS combination, which is the
systematic to quote.

Histogram selection: pass explicit --names, or use --iter to auto-select
the output names of unfold.C / unfold1D.C:
    3D: Bayesian_Unfolded_{AA,AB,BB,rad,full_ungroomed}_iter{N}
    1D: Baysian_Unfolded1Diter{N}

Run in the heppyy environment (needs libRooUnfold only for opening files
that contain RooUnfold objects; plain TH1/TH3 files need nothing extra).

Usage:
    python3 syst_compare.py --base unfolded_base.root \
        --var unfolded_trkeff_s1.root [unfolded_trkeff_s2.root ...] \
        --iter 5 -o syst_trkeff.root
"""

import argparse
import os

import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.SetDefaultSumw2()

EEC_LABELS = ["AA", "AB", "BB", "rad", "full_ungroomed"]


def auto_names(iteration, include_1d):
    """Output histogram names of unfold.C / unfold1D.C for a given iteration."""
    names = [f"Bayesian_Unfolded_{lab}_iter{iteration}" for lab in EEC_LABELS]
    if include_1d:
        names.append(f"Baysian_Unfolded1Diter{iteration}")
    return names


def relative_diff(hbase, hvar, name):
    """Per-bin (var - base)/base as a same-binning histogram. Empty base
    bins get 0 (no information there). Errors are not propagated: this is
    a systematic shift, not a measurement."""
    h = hbase.Clone(name)
    h.SetDirectory(0)
    h.Reset()
    for i in range(hbase.GetNcells()):
        b = hbase.GetBinContent(i)
        if b <= 0.0:
            continue
        h.SetBinContent(i, (hvar.GetBinContent(i) - b) / b)
    return h


def rms_combine(hists, name):
    """Per-bin RMS of a list of same-binning relative-difference histograms."""
    hrms = hists[0].Clone(name)
    hrms.SetDirectory(0)
    hrms.Reset()
    for i in range(hrms.GetNcells()):
        vals = [h.GetBinContent(i) for h in hists]
        hrms.SetBinContent(i, float(np.sqrt(np.mean(np.square(vals)))))
    return hrms


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", required=True, help="unfolded file with the nominal RM")
    ap.add_argument("--var", required=True, nargs="+",
                    help="unfolded file(s) with the varied RM (one per seed)")
    ap.add_argument("--names", nargs="*", default=None,
                    help="histogram names to compare (default: auto from --iter)")
    ap.add_argument("--iter", type=int, default=None,
                    help="unfolding iteration used to auto-select names")
    ap.add_argument("--include-1d", action="store_true",
                    help="also compare the 1D jet-pT result (Baysian_Unfolded1Diter<N>)")
    ap.add_argument("-o", "--output", required=True, help="output ROOT file")
    args = ap.parse_args()

    if args.names is None:
        if args.iter is None:
            ap.error("either --names or --iter is required")
        args.names = auto_names(args.iter, args.include_1d)

    fbase = ROOT.TFile.Open(args.base, "READ")
    if not fbase or fbase.IsZombie():
        raise SystemExit(f"cannot open base file {args.base}")
    fvars = []
    for path in args.var:
        f = ROOT.TFile.Open(path, "READ")
        if not f or f.IsZombie():
            raise SystemExit(f"cannot open variation file {path}")
        fvars.append(f)

    fout = ROOT.TFile(args.output, "RECREATE")
    n_written = 0
    for name in args.names:
        hbase = fbase.Get(name)
        if not hbase:
            print(f"  !! '{name}' not found in base file, skipping")
            continue
        diffs = []
        for iv, (fvar, path) in enumerate(zip(fvars, args.var)):
            hvar = fvar.Get(name)
            if not hvar:
                print(f"  !! '{name}' not found in {os.path.basename(path)}, skipping")
                continue
            tag = f"_seed{iv + 1}" if len(fvars) > 1 else ""
            hd = relative_diff(hbase, hvar, f"{name}_relDiff{tag}")
            hd.Write()
            n_written += 1
            diffs.append(hd)
        if len(diffs) > 1:
            rms_combine(diffs, f"{name}_syst").Write()
            n_written += 1
            print(f"  {name}: {len(diffs)} seeds -> relDiff per seed + RMS syst")
        elif diffs:
            print(f"  {name}: relDiff written")
        else:
            print(f"  !! '{name}': no variation file contained it")

    # provenance
    ROOT.TNamed("syst_base_file", args.base).Write()
    ROOT.TNamed("syst_var_files", "\n".join(args.var)).Write()
    ROOT.TNamed("syst_hist_names", " ".join(args.names)).Write()

    fout.Close()
    print(f"wrote {n_written} histograms to {args.output}")


if __name__ == "__main__":
    main()
