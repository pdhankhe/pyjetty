#!/usr/bin/env python3
"""
pT-hat bin scale factors for the PYTHIA fast-sim production
(slurm_jse_pythia_generate_events_perlmutter.sh), in the same JSON format as
extract_herwig_scalefactors.py, so slurm_rms_etc_systematics.sh
(SYSTEMATIC=generator GENERATOR=pythia) reads them the same way:

    {"<bin label>": {"sigma_nb", "sigma_std", "n_total", "scale_f_nb_per_event", "n_failed"}}

Input: the xsec.json written by pythia_gen_write_hepmc_jse.py in every
    .../pythiagen/hepmc/<jobid>/<label>gev/<core>/xsec.json
sigma_nb = mean sigmaGen over the files of a bin, n_total = sum of the events
written in that bin, scale_f = sigma_nb / n_total.

Only files whose event made it through the whole chain should count: by default
a file is used only if its fast-sim output exists
(tree_fastsim/<jobid>/<label>gev/<core>/AnalysisResultsFastSim.root), so tasks
that failed later in the chain do not dilute the normalization.
(Use --all to count every xsec.json.)

Usage:
    python extract_pythia_scalefactors.py <jobid> [-o pythia_scale_factors_<jobid>.json]
"""

import argparse
import glob
import json
import os

import numpy as np

GENBASE = "/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/generation/blianggi/pythiagen"
TARGET_JET_PTS = [10, 20, 40, 60, 80, 100, 120, 150, 200]
N_DIRS = 500   # array tasks per pT-hat bin


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("jobid")
    ap.add_argument("-o", "--output", default=None,
                    help="output JSON (default: pythia_scale_factors_<jobid>.json next to this script)")
    ap.add_argument("--all", action="store_true", help="use every xsec.json, even if the fast sim is missing")
    args = ap.parse_args()
    out = args.output or os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                      f"pythia_scale_factors_{args.jobid}.json")

    results = {}
    for pt in TARGET_JET_PTS:
        sigmas, n_total, n_failed = [], 0, 0
        for core in range(1, N_DIRS + 1):
            xf = f"{GENBASE}/hepmc/{args.jobid}/{pt}gev/{core}/xsec.json"
            fs = f"{GENBASE}/tree_fastsim/{args.jobid}/{pt}gev/{core}/AnalysisResultsFastSim.root"
            if not os.path.exists(xf) or (not args.all and not os.path.exists(fs)):
                n_failed += 1
                continue
            with open(xf) as f:
                x = json.load(f)
            sigmas.append(x["sigma_gen_nb"])
            n_total += int(x["n_written"])
        if not sigmas:
            print(f"  {pt} GeV: no usable files")
            continue
        s = np.array(sigmas)
        rel = s.std() / s.mean()
        results[str(pt)] = dict(sigma_nb=float(s.mean()), sigma_std=float(s.std()), n_total=n_total,
                                scale_f_nb_per_event=float(s.mean() / n_total), n_failed=n_failed)
        print(f"  {pt:>3} GeV: {len(s)} files ({n_failed} missing/failed), sigma = {s.mean():.4e} nb "
              f"(rel. std {rel:.2%}{'' if rel < 0.01 else ' LARGE, check'}), N = {n_total}, "
              f"scale_f = {s.mean() / n_total:.4e} nb/event")

    with open(out, "w") as f:
        json.dump(results, f, indent=4)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
