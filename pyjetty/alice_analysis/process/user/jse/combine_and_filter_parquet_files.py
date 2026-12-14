# Use this file to combine a number of parquet files into one merged parquet file
# Then filter out just the jets with jet pts being studied
#
# Two ways the generator samples can be organised in pT-hat:
#
#  * open-ended pT-hat bins (Pythia 55555648, Herwig 55293842): each sample has
#    only a lower pT-hat cut, so each jet-pT window [jetpt, next) is taken
#    from the ONE sample in its own <jetpt>gev folder, unweighted.
#
#  * exclusive pT-hat bins (Herwig with MinKT AND MaxKT set, i.e. the 9-bin
#    production): a jet-pT window gets jets from several pT-hat bins, so each
#    window is built from ALL bins, and every jet gets two extra columns:
#       pthat_bin : the pT-hat bin label (event_id/jet_id restart in every bin,
#                   so jets must be grouped by (pthat_bin, event_id, jet_id))
#       mc_weight : that bin's scale factor sigma/N (scale_f_nb_per_event from
#                   extract_herwig_scalefactors.py)
#    process_jets_jse.py and precompute_avg_pt_rad.py use both columns when
#    present. The output files keep the same names and folders as before.

import duckdb
import glob
import json
import os

# User parameters!
# =============================================
generator = "herwig"  # "pythia" or "herwig"
include_narrow = False  # also produce the narrow (jetpt --> jetpt*1.1) filtered files
# =============================================

exclusive_pthat_bins = False
if generator == "pythia":
    jobid = "55555648"
    base_outputdir = f"/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/jse/pythia_otf/{jobid}"
elif generator == "herwig":
    # jobid = "1006458" #hiccup
    # base_outputdir = f"/rstorage/generators/herwig_alice/tree_gen/{jobid}" #hiccup
    jobid = "55293842" #perlmutter  -- set to the 9-bin (exclusive pT-hat) production
    base_outputdir = f"/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/generation/blianggi/herwiggen/tree_gen/{jobid}" #perlmutter
    # True for productions made with MinKT AND MaxKT (herwig/config/<N>/LHC_5360_MPI_jse.in)
    exclusive_pthat_bins = False
    scale_factor_json = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                     f"herwig_scale_factors_{jobid}.json")

jet_pts = [10, 20, 40, 60, 80, 100, 120, 150, 200, 500]

# Wide jet pt bins [target, next target) -> 10-20 ... 200-500, the same
# convention as process_jets_jse.py. The last target (500) is only the top
# edge of the 200-500 bin, so it gets no wide-filtered file of its own.
wide_hi = dict(zip(jet_pts[:-1], jet_pts[1:]))

conn = duckdb.connect()
conn.execute("SET memory_limit='50GB'")  # adjust to what's available on your machine
conn.execute("SET threads=4")             # reduce from default (usually = num CPU cores)
conn.execute("SET preserve_insertion_order=false")


def folder(jetpt):
    return f"{base_outputdir}/{jetpt}gev/"


def combined_path(jetpt):
    return f"{folder(jetpt)}JetsForAnalysisCombined.parquet"


# -----------------------------------------------------------------------------
# Step 1: per folder (= per pT-hat bin), merge all individual parquet files
# into one combined file, if it doesn't already exist - this might go OOM
# -----------------------------------------------------------------------------
available = []      # folders with a combined file
for jetpt in jet_pts:
    print(f"Merging jetpt {jetpt}")
    comb_output_path = combined_path(jetpt)

    # Check that input files exist before attempting to merge
    input_files = glob.glob(f"{folder(jetpt)}/**/JetsForAnalysis.parquet", recursive=True)
    if not input_files:
        print(f"No JetsForAnalysis.parquet files found for jetpt={jetpt}, skipping...")
        continue
    print(f"Found {len(input_files)} input files for jetpt={jetpt}")

    if os.path.exists(comb_output_path):
        print(f"Combined file already exists, skipping merge: {comb_output_path}")
    else:
        print(f"Merging into {comb_output_path}...")
        conn.execute(f"""
            COPY (
                SELECT * FROM '{folder(jetpt)}/**/JetsForAnalysis.parquet'
            ) TO '{comb_output_path}' (FORMAT 'PARQUET')
        """)
        result = conn.execute(f"SELECT COUNT(*) FROM '{comb_output_path}'").fetchone()
        print(f"Combined file created with {result[0]} rows")
    available.append(jetpt)


# -----------------------------------------------------------------------------
# Source of jets for a jet-pt window
# -----------------------------------------------------------------------------
if exclusive_pthat_bins:
    with open(scale_factor_json) as f:
        scale_factors = json.load(f)
    missing = [b for b in available if str(b) not in scale_factors]
    if missing:
        raise SystemExit(f"No scale factor in {scale_factor_json} for pT-hat bins {missing}")
    print("pT-hat bin weights (sigma/N, nb/event): " +
          ", ".join(f"{b}: {scale_factors[str(b)]['scale_f_nb_per_event']:.4e}" for b in available))


def window_select(jetpt, where):
    """SQL selecting the jets of one jet-pt window."""
    if not exclusive_pthat_bins:
        # open-ended pT-hat bins: the window comes from its own folder only
        return f"SELECT * FROM '{combined_path(jetpt)}' WHERE {where}"
    # exclusive pT-hat bins: the window gets jets from every bin, weighted
    parts = [f"SELECT *, CAST({b} AS INTEGER) AS pthat_bin, "
             f"CAST({scale_factors[str(b)]['scale_f_nb_per_event']!r} AS DOUBLE) AS mc_weight "
             f"FROM '{combined_path(b)}' WHERE {where}"
             for b in available]
    return "\nUNION ALL\n".join(parts)


# -----------------------------------------------------------------------------
# Steps 2 and 3: filter into jet-pt windows
# -----------------------------------------------------------------------------
for jetpt in jet_pts:
    if not exclusive_pthat_bins and jetpt not in available:
        continue
    os.makedirs(folder(jetpt), exist_ok=True)

    # Step 2: wide jet pt bin [jetpt, next target).
    # Half-open interval: jets exactly on a bin edge belong to the higher bin only.
    if jetpt in wide_hi:
        bin_hi = wide_hi[jetpt]
        filtered_output_path = f"{folder(jetpt)}FilteredJetsForAnalysisCombined.parquet"
        print(f"Filtering into {filtered_output_path} (bin {jetpt}-{bin_hi} GeV)...")
        conn.execute(f"""
            COPY (
                {window_select(jetpt, f"jet_pt >= {jetpt} AND jet_pt < {bin_hi}")}
            ) TO '{filtered_output_path}' (FORMAT 'PARQUET')
        """)
        result = conn.execute(f"SELECT COUNT(*) FROM '{filtered_output_path}'").fetchone()
        print(f"Done! Filtered data saved to {filtered_output_path}")
        print(f"Number of rows kept: {result[0]}")
    else:
        print(f"No wide bin for jetpt={jetpt} (top edge only), skipping wide filter")

    # Step 3 (optional): narrower jet pt window (jetpt --> jetpt*1.1)
    if include_narrow:
        upper_narrow = int(jetpt * 1.1)
        filtered_narrow_output_path = f"{folder(jetpt)}FilteredJetsForAnalysisCombined_{jetpt}_{upper_narrow}.parquet"
        print(f"Filtering into {filtered_narrow_output_path}...")
        conn.execute(f"""
            COPY (
                {window_select(jetpt, f"jet_pt >= {jetpt} AND jet_pt <= {upper_narrow}")}
            ) TO '{filtered_narrow_output_path}' (FORMAT 'PARQUET')
        """)
        result = conn.execute(f"SELECT COUNT(*) FROM '{filtered_narrow_output_path}'").fetchone()
        print(f"Done! Filtered data saved to {filtered_narrow_output_path}")
        print(f"Number of rows kept: {result[0]}")

conn.close()
