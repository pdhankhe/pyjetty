# Use this file to combine a number of parquet files into one merged parquet file
# Then filter out just the jets with jet pts being studied

import duckdb
import glob
import os

# User parameters!
# =============================================
generator = "herwig"  # "pythia" or "herwig"
include_narrow = False  # also produce the narrow (jetpt --> jetpt*1.1) filtered files
# =============================================

if generator == "pythia":
    jobid = "55555648"
    base_outputdir = f"/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/jse/pythia_otf/{jobid}"
elif generator == "herwig":
    # jobid = "1006458" #hiccup
    # base_outputdir = f"/rstorage/generators/herwig_alice/tree_gen/{jobid}" #hiccup
    jobid = "55293842" #perlmutter
    base_outputdir = f"/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/generation/blianggi/herwiggen/tree_gen/{jobid}" #perlmutter

jet_pts = [10, 20, 40, 60, 80, 100, 120, 150, 200, 500]

# Wide jet pt bins [target, next target) -> 10-20 ... 200-500, the same
# convention as process_jets_jse.py. The last target (500) is only the top
# edge of the 200-500 bin, so it gets no wide-filtered file of its own.
wide_hi = dict(zip(jet_pts[:-1], jet_pts[1:]))

conn = duckdb.connect()
conn.execute("SET memory_limit='50GB'")  # adjust to what's available on your machine
conn.execute("SET threads=4")             # reduce from default (usually = num CPU cores)
conn.execute("SET preserve_insertion_order=false")

for i, jetpt in enumerate(jet_pts):
    print(f"Merging and filtering jetpt {jetpt}")

    outf_path_jetpt = f"{base_outputdir}/{jetpt}gev/"
    comb_output_path = f"{outf_path_jetpt}JetsForAnalysisCombined.parquet"
    filtered_output_path = f"{outf_path_jetpt}FilteredJetsForAnalysisCombined.parquet"

    # Check that input files exist before attempting to merge
    input_files = glob.glob(f"{outf_path_jetpt}/**/JetsForAnalysis.parquet", recursive=True)
    if not input_files:
        print(f"No JetsForAnalysis.parquet files found for jetpt={jetpt}, skipping...")
        continue

    print(f"Found {len(input_files)} input files for jetpt={jetpt}")

    # Step 1: Merge all individual parquet files into one combined file, if it doesn't already exist - this might go OOM
    if os.path.exists(comb_output_path):
        print(f"Combined file already exists, skipping merge: {comb_output_path}")
    else:
        print(f"Merging into {comb_output_path}...")
        conn.execute(f"""
            COPY (
                SELECT * FROM '{outf_path_jetpt}/**/JetsForAnalysis.parquet'
            ) TO '{comb_output_path}' (FORMAT 'PARQUET')
        """)
        result = conn.execute(f"SELECT COUNT(*) FROM '{comb_output_path}'").fetchone()
        print(f"Combined file created with {result[0]} rows")

    # Step 2: Filter the combined file by the wide jet pt bin [jetpt, next target).
    # Half-open interval: jets exactly on a bin edge belong to the higher bin only.
    if jetpt in wide_hi:
        bin_hi = wide_hi[jetpt]
        print(f"Filtering into {filtered_output_path} (bin {jetpt}-{bin_hi} GeV)...")
        conn.execute(f"""
            COPY (
                SELECT * FROM '{comb_output_path}'
                WHERE jet_pt >= {jetpt} AND jet_pt < {bin_hi}
            ) TO '{filtered_output_path}' (FORMAT 'PARQUET')
        """)
        result = conn.execute(f"SELECT COUNT(*) FROM '{filtered_output_path}'").fetchone()
        print(f"Done! Filtered data saved to {filtered_output_path}")
        print(f"Number of rows kept: {result[0]}")
    else:
        print(f"No wide bin for jetpt={jetpt} (top edge only), skipping wide filter")

    # Step 3 (optional): Filter the combined file by narrower jet pt window (jetpt --> jetpt*1.1)
    if include_narrow:
        upper_narrow = int(jetpt * 1.1)
        filtered_narrow_output_path = f"{outf_path_jetpt}FilteredJetsForAnalysisCombined_{jetpt}_{upper_narrow}.parquet"
        print(f"Filtering into {filtered_narrow_output_path}...")
        conn.execute(f"""
            COPY (
                SELECT * FROM '{comb_output_path}'
                WHERE jet_pt >= {jetpt} AND jet_pt <= {upper_narrow}
            ) TO '{filtered_narrow_output_path}' (FORMAT 'PARQUET')
        """)
        result = conn.execute(f"SELECT COUNT(*) FROM '{filtered_narrow_output_path}'").fetchone()
        print(f"Done! Filtered data saved to {filtered_narrow_output_path}")
        print(f"Number of rows kept: {result[0]}")

conn.close()