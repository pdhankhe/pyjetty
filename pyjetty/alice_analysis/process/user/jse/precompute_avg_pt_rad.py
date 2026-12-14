#!/usr/bin/env python3
"""
Precompute average radiator pT (avg_pt_rad) for the JSE analysis.

Does a single pass over all jets for each input file, selects the split
according to each cut config, and records the mean radiator pT.

Saves results to a JSON file keyed by source range (e.g. "50-60", "50-55")
and flattened config tag (e.g. "inclusive_sd0.1") that the main analysis
script can read.

Run as:
    python precompute_avg_pt_rad.py pythia
    python precompute_avg_pt_rad.py herwig
    (add --narrow to also process the narrow jetpt*1.1 sample files)
"""

import pandas as pd
import fastjet as fj
import fjcontrib
import argparse
import os
import json

# Herwig production to read; keep in step with process_jets_jse.py
HERWIG_JOBID = "55293842"


class AvgPtRadCalculator:
    def __init__(self, gen, narrow=False):
        self.gen = gen
        self.narrow = narrow
        # Same targets as process_jets_jse.py: wide bins are
        # [target, next target) -> 10-20 ... 200-500; the last target (500)
        # is only the top edge of the 200-500 bin (no wide source of its own).
        self.target_jet_pts = [10, 20, 40, 60, 80, 100, 120, 150, 200, 500]
        self.partontypes = ["inclusive", "quark", "gluon"]

        self.jet_R = 0.4
        self.jet_def_ca = fj.JetDefinition(fj.cambridge_algorithm, 1.0)

        # Matches the default zcuts of process_jets_jse.py
        self.cut_configs = [("sd", 0.1), ("sd", 0.2), ("maxkt", None)]

        self.trk_thrd = 1

        self.out_path = (
            f"/global/cfs/cdirs/alice/blianggi/mypyjetty/storage/jse/rootfiles/"
            f"avg_pt_rad_{self.gen}.json"
        )

    def get_parton_type(self, pid: int) -> str:
        if abs(pid) in {1, 2, 3, 4, 5, 6}:
            return "quark"
        elif pid == 21:
            return "gluon"
        elif pid == 22:
            return "photon"
        else:
            return "unknown"

    def format_cut_tag(self, cut_mode, cut_value):
        if cut_mode == "sd":
            return f"sd{str(cut_value)}"
        if cut_mode == "maxkt":
            return "maxkt"
        return f"{cut_mode}{str(cut_value)}"

    def select_split(self, lund_plane_elements, cut_mode, cut_value):
        if cut_mode == "sd":
            for d in lund_plane_elements:
                if d.z() > cut_value:
                    return d
            return None
        if cut_mode == "maxkt":
            filtered = [d for d in lund_plane_elements if d.kt() > 1.0]
            return max(filtered, key=lambda d: d.kt(), default=None) if filtered else None
        return None

    def get_sources(self, target_jetpt, bin_hi=None, include_narrow=False):
        """Return {source_range_label: path} for a given target jet pt.
        bin_hi is the wide-bin upper edge (None for the last target, which
        has no wide bin of its own). include_narrow adds the narrow
        (jetpt --> jetpt*1.1) sources."""
        if self.gen == "pythia":
            base = (
                f"/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/"
                f"AnalysisResults/blianggi/jse/pythia_otf/55555648/{target_jetpt}gev"
            )
        elif self.gen == "herwig":
            base = (
                f"/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/"
                f"generation/blianggi/herwiggen/tree_gen/{HERWIG_JOBID}/{target_jetpt}gev"
            )
        else:
            raise ValueError(f"Unknown gen: {self.gen}")

        sources = {}
        if bin_hi is not None:
            sources[f"{target_jetpt}-{bin_hi}"] = (
                f"{base}/FilteredJetsForAnalysisCombined.parquet"
            )
        if include_narrow:
            narrow_hi = int(round(target_jetpt * 1.1))  # e.g. 50 -> 55, 100 -> 110
            sources[f"{target_jetpt}-{narrow_hi}"] = (
                f"{base}/FilteredJetsForAnalysisCombined_{target_jetpt}_{narrow_hi}.parquet"
            )
        return sources

    def process_file(self, path):
        """Single pass over one parquet file. Returns dict:
        results["<partontype>_<cut_tag>"] = {'avg_pt_rad': float, 'n_jets': int}
        """
        if not os.path.exists(path):
            print(f"  WARNING: file not found, skipping: {path}")
            return None

        df = pd.read_parquet(path)
        # Exclusive pT-hat bins (see combine_and_filter_parquet_files.py):
        # group by pthat_bin too (event_id/jet_id restart per bin) and weight
        # each jet by mc_weight. Without these columns: unweighted, as before.
        has_pthat_bin = 'pthat_bin' in df.columns
        has_mc_weight = 'mc_weight' in df.columns
        group_cols = (['pthat_bin'] if has_pthat_bin else []) + ['event_id', 'jet_id']
        grouped_jets = df.groupby(group_cols)

        # accumulators: sums[cut_tag][partontype] = [sum_w*rad_pt, sum_w, n]
        sums = {}
        for cut_mode, cut_value in self.cut_configs:
            cut_tag = self.format_cut_tag(cut_mode, cut_value)
            sums[cut_tag] = {pt: [0.0, 0.0, 0] for pt in self.partontypes}

        for group_key, jet_constituents in grouped_jets:
            w = float(jet_constituents['mc_weight'].values[0]) if has_mc_weight else 1.0
            jet_parton_pid = jet_constituents['parton_pid'].values[0]
            jet_true_type = self.get_parton_type(jet_parton_pid)

            pj_particles = [
                fj.PseudoJet(row.c_px, row.c_py, row.c_pz, row.c_e)
                for row in jet_constituents.itertuples()
            ]
            cs = fj.ClusterSequence(pj_particles, self.jet_def_ca)
            jets = fj.sorted_by_pt(cs.inclusive_jets())
            if not jets:
                continue
            jet = jets[0]

            lund_gen = fjcontrib.LundGenerator(self.jet_def_ca)
            lund_plane_elements = lund_gen.result(jet)

            # For each cut config, the selected split (and thus radiator) differs
            for cut_mode, cut_value in self.cut_configs:
                cut_tag = self.format_cut_tag(cut_mode, cut_value)
                selected_d = self.select_split(lund_plane_elements, cut_mode, cut_value)
                if selected_d is None:
                    continue
                parent_radiator = selected_d.pair()
                subjets = parent_radiator.pieces()
                if len(subjets) != 2:
                    continue
                rad_pt = parent_radiator.perp()

                # Fill for every partontype this jet qualifies for
                for pt in self.partontypes:
                    if pt == "inclusive" or jet_true_type == pt:
                        sums[cut_tag][pt][0] += w * rad_pt
                        sums[cut_tag][pt][1] += w
                        sums[cut_tag][pt][2] += 1

        # build flattened results: "<partontype>_<cut_tag>"
        results = {}
        for cut_tag, per_parton in sums.items():
            for pt, (s, sw, n) in per_parton.items():
                avg = s / sw if sw > 0 else None
                # n_jets: unweighted number of jets (statistics)
                results[f"{pt}_{cut_tag}"] = {"avg_pt_rad": avg, "n_jets": n}
        return results

    def run(self):
        all_results = {"gen": self.gen, "sources": {}}

        # Preserve entries from a previous run (e.g. the old 50-60/100-120/...
        # campaign and its narrow variants) instead of dropping them.
        if os.path.exists(self.out_path):
            try:
                with open(self.out_path) as f:
                    prev = json.load(f)
                all_results["sources"].update(prev.get("sources", {}))
                print(f"Loaded {len(prev.get('sources', {}))} existing source entries to preserve")
            except (json.JSONDecodeError, OSError) as e:
                print(f"WARNING: could not read existing {self.out_path} ({e}); starting fresh")

        for i, target_jetpt in enumerate(self.target_jet_pts):
            bin_hi = self.target_jet_pts[i + 1] if i + 1 < len(self.target_jet_pts) else None
            sources = self.get_sources(target_jetpt, bin_hi, include_narrow=self.narrow)
            for source_label, path in sources.items():
                print(f"Processing {source_label}: {path}")
                res = self.process_file(path)
                if res is None:
                    continue
                all_results["sources"][source_label] = res
                # print a short summary
                for config_tag, info in res.items():
                    avg = info["avg_pt_rad"]
                    avg_str = f"{avg:.3f}" if avg is not None else "n/a"
                    print(f"    {config_tag:22s}: avg_pt_rad = {avg_str}  (n={info['n_jets']})")

        os.makedirs(os.path.dirname(self.out_path), exist_ok=True)
        with open(self.out_path, "w") as f:
            json.dump(all_results, f, indent=2)
        print(f"\nWrote avg_pt_rad values to {self.out_path}")
        return all_results


def main():
    parser = argparse.ArgumentParser(description="Precompute avg radiator pT for JSE analysis")
    parser.add_argument("gen", choices=["pythia", "herwig"], help="Generator to process")
    parser.add_argument("--narrow", action="store_true",
                        help="Also process the narrow (jetpt --> jetpt*1.1) sample files "
                             "and store their avg_pt_rad entries")
    args = parser.parse_args()

    calc = AvgPtRadCalculator(args.gen, narrow=args.narrow)
    calc.run()


if __name__ == "__main__":
    main()


'''
### Output Structure Example:
{
  "gen": "pythia",
  "sources": {
    "50-60": {
      "inclusive_sd0.1": {"avg_pt_rad": 42.1, "n_jets": 12345},
      "quark_sd0.1":     {"avg_pt_rad": 44.0, "n_jets": 6000},
      "gluon_sd0.1":     {"avg_pt_rad": 40.5, "n_jets": 6345},
      "inclusive_maxkt": {"avg_pt_rad": 38.2, "n_jets": 12000},
      "quark_maxkt":     {"avg_pt_rad": 39.9, "n_jets": 5800},
      "gluon_maxkt":     {"avg_pt_rad": 36.8, "n_jets": 6200}
    },
    "50-55":  { ... },
    "100-120": { ... },
    "100-110": { ... },
    ...
  }
}
'''