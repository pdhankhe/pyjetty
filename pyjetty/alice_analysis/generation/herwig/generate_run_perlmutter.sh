#!/bin/bash

BASE_DIR=/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/generation/herwig

# 9 pT-hat bins, matching JET_PTS=(10 20 40 60 80 100 120 150 200) in
# slurm_jse_herwig_generate_events_perlmutter.sh (bin N -> config/N, run/N).
# The configs used for job 55293842 (4 bins, MinKT 40/80/160/400) are in config_old_55293842/.
for BIN in $(seq 1 9);
do
    echo "Generating bin: $BIN"
    mkdir -p $BASE_DIR/run/$BIN
    cd $BASE_DIR/run/$BIN
    Herwig read $BASE_DIR/config/$BIN/LHC_5360_MPI_jse.in
    # Herwig read $BASE_DIR/config/$BIN/LHC_13000_HF_MPI.in
done
