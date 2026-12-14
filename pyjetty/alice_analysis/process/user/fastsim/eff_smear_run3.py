#!/usr/bin/env python3
"""
Run 3 version of eff_smear.py, WITHOUT modifying eff_smear.py.

eff_smear.py is imported unchanged and run with its normal flow
(eta cut -> efficiency cut -> Gaussian pT smearing -> AnalysisResultsFastSim.root).
Only the two Run 2 (LHC18b8) inputs are replaced, for this process only:

  * tracking efficiency: the Run 2 curve (cstoy/tr_eff.root, pT only) is
    replaced by the Run 3 map from make_run3_fastsim_params.py
    (--eff-mode species: per species pi/K/p/e+mu/other, default;
     --eff-mode inclusive: one pT-only curve, like the Run 2 flow)
  * --ENC (needed for fastsim_make_rms.py): ParticleMCIndex is computed with
    a vectorized equivalent of eff_smear.add_mc_index
  * pT resolution: eff_smear.sigma_pt() (Run 2 fit) is replaced by the
    Run 3 sigma(pT)/pT (--sigma-def core: Gaussian-core fit, default;
    --sigma-def rms: RMS within |rel| < 0.5, which includes the tails)

Same command-line options as eff_smear.py, plus --params, --eff-mode,
--sigma-def and --seed:
  python eff_smear_run3.py -i AnalysisResultsGen.root -o <outdir>
"""

import argparse
import os
import random
import sys

import numpy as np
import ROOT

# the unmodified Run 2 script, used as a module
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eff_smear as es                                   # noqa: E402

DEFAULT_PARAMS = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                              "run3_fastsim_params_LHC26c5.root")

# must match make_run3_fastsim_params.py
SPECIES = {"pi": [211], "K": [321], "p": [2212], "emu": [11, 13], "other": None}
# A bin is "precise" if its denominator has enough effective entries,
# (sum w)^2 / sum w^2, and its efficiency uncertainty is small. (An efficiency
# of exactly 0, e.g. charged strange baryons at low pT, has zero uncertainty and
# is precise.) Imprecise species bins use the inclusive value; imprecise
# inclusive bins (e.g. the last, 150-200 GeV) use the nearest precise bin.
MIN_EFF_ENTRIES = 200
MAX_EFF_ERR = 0.02


def precise_bins(f, name, nb):
    h, den = f.Get(f"eff_{name}"), f.Get(f"eff_{name}_den")
    v = np.array([h.GetBinContent(i) for i in range(1, nb + 1)])
    e = np.array([h.GetBinError(i) for i in range(1, nb + 1)])
    w = np.array([den.GetBinContent(i) for i in range(1, nb + 1)])
    w_err = np.array([den.GetBinError(i) for i in range(1, nb + 1)])
    n_eff = np.divide(w * w, w_err * w_err, out=np.zeros(nb), where=w_err > 0)
    return v, (n_eff >= MIN_EFF_ENTRIES) & (e < MAX_EFF_ERR)


def species_index(abs_pdg):
    out = np.full(len(abs_pdg), len(SPECIES) - 1, dtype=np.int32)
    for i, (name, codes) in enumerate(SPECIES.items()):
        if codes is not None:
            out[np.isin(abs_pdg, codes)] = i
    return out


class Run3Params:
    """Run 3 efficiency and resolution, read from make_run3_fastsim_params.py output."""

    def __init__(self, path, sigma_def="core"):
        f = ROOT.TFile.Open(path, "READ")
        if not f or f.IsZombie():
            sys.exit(f"Cannot open Run 3 fast-sim parameter file {path}")

        # --- efficiency: bin edges + per-species values (imprecise bins -> inclusive)
        h_all = f.Get("eff_all")
        nb = h_all.GetNbinsX()
        self.edges = np.array([h_all.GetBinLowEdge(i) for i in range(1, nb + 2)])
        eff_all, good = precise_bins(f, "all", nb)
        good_all = np.flatnonzero(good)
        nearest = good_all[np.abs(np.arange(nb)[:, None] - good_all[None, :]).argmin(axis=1)]
        self.eff_all = eff_all[nearest]
        self.n_replaced_all = int(nb - len(good_all))
        self.eff_sp = []
        for s in SPECIES:
            v, good = precise_bins(f, s, nb)
            self.eff_sp.append(np.where(good, v, self.eff_all))
        self.eff_sp = np.array(self.eff_sp)

        # --- resolution: measured points; above the last point sigma/pT is
        # scaled proportionally to pT from the last point (curvature-dominated)
        g = f.Get(f"sigma_rel_{sigma_def}")
        self.sig_x = np.array([g.GetX()[i] for i in range(g.GetN())])
        self.sig_y = np.array([g.GetY()[i] for i in range(g.GetN())])
        self.source = f.Get("source").GetTitle() if f.Get("source") else path
        f.Close()

    def efficiency(self, pt, sp=None):
        """Vectorized efficiency; pT outside the map uses the first/last bin."""
        ib = np.clip(np.searchsorted(self.edges, pt, side="right") - 1, 0, len(self.eff_all) - 1)
        if sp is None:
            return self.eff_all[ib]
        return self.eff_sp[sp, ib]

    def sigma_pt(self, pt):
        """Absolute sigma(pT) in GeV, same signature as eff_smear.sigma_pt."""
        if pt <= self.sig_x[-1]:
            rel = np.interp(pt, self.sig_x, self.sig_y)   # constant below the first point
        else:
            rel = self.sig_y[-1] * pt / self.sig_x[-1]
        return pt * rel


def install_run3(params, eff_mode):
    """Swap the Run 2 inputs of the eff_smear module for the Run 3 ones."""
    es.sigma_pt = params.sigma_pt          # looked up at call time in apply_pt_smear

    def apply_eff_cut_run3(self, df):
        pt = df["ParticlePt"].to_numpy()
        sp = None
        if eff_mode == "species":
            sp = species_index(np.abs(df["ParticlePID"].to_numpy()).astype(np.int64))
        keep = np.random.random(len(pt)) < params.efficiency(pt, sp)
        df = df[keep]
        print("%i out of %i total truth tracks deleted after efficiency cut (Run 3, %s)." %
              (self.nTracks_truth - len(df), self.nTracks_truth, eff_mode))
        return df

    es.eff_smear.apply_eff_cut = apply_eff_cut_run3

    # --ENC: ParticleMCIndex = position of the particle within its event in the
    # truth tree (tree_Particle_gen), i.e. the label linking each fast-sim track
    # to its generator particle. Same definition as eff_smear.add_mc_index,
    # but vectorized (the original scans all particles once per event: hours
    # for a 30k-event Herwig file) and independent of the row ordering.
    def add_mc_index_fast(self, df):
        df["ParticleMCIndex"] = df.groupby(["run_number", "ev_id"], sort=False).cumcount().to_numpy()
        return df

    es.eff_smear.add_mc_index = add_mc_index_fast


def main():
    parser = argparse.ArgumentParser(description="Fast Simulation Generator (Run 3 parameters)")
    # --- same options as eff_smear.py ---
    parser.add_argument("-i", "--inputFile", action="store", type=str, metavar="inputFile",
                        default="AnalysisResults.root", help="Path of ROOT file containing MC TTrees")
    parser.add_argument("-o", "--outputDir", action="store", type=str, metavar="outputDir",
                        default="./TestOutput", help="Output path for fast sim ROOT TTree")
    parser.add_argument('--jetscape', action='store_true')
    parser.add_argument('--ENC', action='store_true')
    parser.add_argument('-nevt', help="# of processing events (0 means all events)", default=0, type=int)
    parser.add_argument('-nevt_skip', help="# of skipping events", default=0, type=int)
    # --- Run 3 options ---
    parser.add_argument("--params", default=DEFAULT_PARAMS,
                        help="Run 3 parameter file from make_run3_fastsim_params.py")
    parser.add_argument("--eff-mode", choices=["species", "inclusive"], default="species",
                        help="efficiency per particle species (default) or pT-only")
    parser.add_argument("--sigma-def", choices=["core", "rms"], default="core",
                        help="pT resolution: Gaussian-core sigma (default) or RMS incl. tails")
    parser.add_argument("--seed", type=int, default=None,
                        help="random seed for efficiency and smearing (default: not reproducible)")
    args = parser.parse_args()

    if args.seed is not None:
        np.random.seed(args.seed)
        random.seed(args.seed)

    params = Run3Params(args.params, args.sigma_def)
    install_run3(params, args.eff_mode)

    print('Configuring (Run 3 parameters)...')
    print(f'inputFile: {args.inputFile}')
    print(f'outputDir: {args.outputDir}')
    print(f'params: {args.params} [{params.source}]')
    print(f'efficiency mode: {args.eff_mode}, resolution: {args.sigma_def}, seed: {args.seed}')

    if not os.path.exists(args.inputFile):
        print('File "{0}" does not exist! Exiting!'.format(args.inputFile))
        sys.exit(0)

    processor = es.eff_smear(inputFile=args.inputFile, outputDir=args.outputDir,
                             is_jetscape=args.jetscape, is_ENC=args.ENC,
                             numberOfEvents=args.nevt, numberOfSkipEvents=args.nevt_skip)
    processor.eff_smear()


if __name__ == "__main__":
    main()
