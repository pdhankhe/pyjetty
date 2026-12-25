#! /bin/bash

#SBATCH --job-name="generateherwig_jse"
#SBATCH --nodes=1 --ntasks=1
#SBATCH --account=alice
#SBATCH --qos=shared
#SBATCH --constraint=cpu
#SBATCH --time=8:00:00
#SBATCH --array=1-4500
#SBATCH --exclude=nid004104,nid004160,nid004149
#SBATCH --output=/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/herwig/slurm-%A_%a.out
#SBATCH --mem=20GB

# =============================================================================
# Herwig event generation + everything downstream, per array task:
#   1. generate  : Herwig -> hepmc/<JOB>/<bin>gev/<core>/LHC_5360_MPI_jse-S<seed>.{hepmc,log}
#   2. convert   : hepmc + Herwig event log -> tree_gen/<JOB>/.../AnalysisResultsGen.root
#                  (the log is the ONLY source of the hard partons -> tree_ParentParton_jse)
#   3. jets      : herwig_make_jets.py -> tree_gen/<JOB>/.../{AnalysisResults.root,JetsForAnalysis.parquet}
#   4. fastsim   : eff_smear_run3.py   -> tree_fastsim/<JOB>/.../AnalysisResultsFastSim.root
#   5. cleanup   : ONLY if 2-4 all succeeded: compress the hepmc, delete the Herwig log
# Every step checks its output; on any failure the task stops (exit 1) and the
# hepmc + log are left untouched so the processing can be rerun.
#
# HOW TO RUN
#   One job (default):
#     sbatch slurm_jse_herwig_generate_events_perlmutter.sh
#   Two jobs:
#     sbatch --export=ALL,STAGE=generate slurm_jse_herwig_generate_events_perlmutter.sh
#         -> prints job id <GEN>; only step 1, hepmc + log are kept
#     sbatch --export=ALL,STAGE=process,GEN_JOBID=<GEN> slurm_jse_herwig_generate_events_perlmutter.sh
#         -> steps 2-5 on the existing files of job <GEN>; outputs go to tree_gen/<GEN>, tree_fastsim/<GEN>
#   Rerun only some tasks: add --array=<list> (task -> bin/core mapping below is unchanged).
#   Rerun failed processing of a one-job run: STAGE=process,GEN_JOBID=<that job id>.
#   Every sbatch gets a NEW job id, so to put several submissions into the SAME
#   output folders (e.g. a 2-task test first, then the rest) pass OUT_JOBID:
#     sbatch --array=1,4500 slurm_jse_herwig_generate_events_perlmutter.sh          # -> job id <ID>
#     sbatch --array=2-4499 --export=ALL,OUT_JOBID=<ID> slurm_jse_herwig_generate_events_perlmutter.sh
#   All 4500 tasks then live under hepmc/<ID>, tree_gen/<ID>, tree_fastsim/<ID>
#   (slurm logs keep their own job id in the file name, all in tree_gen/<ID>/slurm-output).
#
# Options (--export=ALL,...):
#   STAGE      all | generate | process        (default all)
#   OUT_JOBID  write into the folders of this job id instead of a new one (STAGE=all/generate)
#   GEN_JOBID  job id whose hepmc to process   (required for STAGE=process)
#   XZ_LEVEL   xz compression level of the hepmc (default 6; 9 is much slower on 1 CPU)
#   KEEP_HEPMC 0 -> delete the hepmc instead of compressing it (default 1 = keep, compressed)
# =============================================================================

STAGE=${STAGE:-all}
XZ_LEVEL=${XZ_LEVEL:-6}
KEEP_HEPMC=${KEEP_HEPMC:-1}

case "$STAGE" in
    all|generate) RUN_JOBID=${OUT_JOBID:-$SLURM_ARRAY_JOB_ID} ;;
    process)
        if [ -z "$GEN_JOBID" ]; then echo "ERROR: STAGE=process needs GEN_JOBID"; exit 1; fi
        RUN_JOBID=$GEN_JOBID ;;
    *) echo "ERROR: unknown STAGE='$STAGE' (all | generate | process)"; exit 1 ;;
esac

# I want to generate files files with 150K events. I need about 100x the events.
# Before, I generated 8000 events per file. --> Going to try 5k-->10k-->30k events per file. --> 500 files per pt hat bin --> could shorten time to 3:00:00? (taking ~30 min on perlmutter)

# JET_PTS=(50 100 200 500)
JET_PTS=(10 20 40 60 80 100 120 150 200)
echo "Number of pT-hat bins: ${#JET_PTS[@]}"

NEVENTS_PER_FILE=30000

PT_BIN=$(( (SLURM_ARRAY_TASK_ID - 1) / 500 + 1 )) # 500 files per pt hat bin
CORE_IN_BIN=$(( (SLURM_ARRAY_TASK_ID - 1) % 500 + 1 )) # 500 files per pt hat bin

CURRENT_PT=${JET_PTS[$((PT_BIN - 1))]}
# PT_HAT_MIN=$(( CURRENT_PT * 80 / 100 ))
SEED=$(( ($CORE_IN_BIN - 1) * NEVENTS_PER_FILE + 1111 ))
EVNUM_START=$(( NEVENTS_PER_FILE * (CORE_IN_BIN - 1) ))

GENBASE=/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/generation/blianggi/herwiggen
HERWIG_SCRIPT_MPI="/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/generation/herwig/run/$PT_BIN/LHC_5360_MPI_jse.run"
OUTDIR="$GENBASE/hepmc/$RUN_JOBID/${CURRENT_PT}gev/$CORE_IN_BIN"
GEN_OUTPUT_DIR="$GENBASE/tree_gen/$RUN_JOBID/${CURRENT_PT}gev/$CORE_IN_BIN"
FASTSIM_OUTPUT_DIR="$GENBASE/tree_fastsim/$RUN_JOBID/${CURRENT_PT}gev/$CORE_IN_BIN"
# Herwig names its output after the .run file and the seed
HEPMC_FILE="$OUTDIR/LHC_5360_MPI_jse-S${SEED}.hepmc"
HERWIG_LOG_FILE="$OUTDIR/LHC_5360_MPI_jse-S${SEED}.log"

GENERATION_DIR=/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/generation
JETS_SCRIPT=/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/process/user/jse/herwig_make_jets.py
FASTSIM_DIR=/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/process/user/fastsim
CONFIG=/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/config/jse/pp/configcuts_ptbin.yaml

echo "=============================================="
echo "STAGE: $STAGE   task $SLURM_ARRAY_TASK_ID -> ${CURRENT_PT} GeV bin, core $CORE_IN_BIN, seed $SEED"
echo "hepmc:   $HEPMC_FILE"
echo "tree:    $GEN_OUTPUT_DIR"
echo "fastsim: $FASTSIM_OUTPUT_DIR"
echo "=============================================="

# Move this task's stdout next to the outputs; called on every exit path
finish() {
    local status=$1
    echo "=== task finished with status $status (STAGE=$STAGE) ==="
    mkdir -p $GENBASE/tree_gen/${RUN_JOBID}/slurm-output
    mv /global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/herwig/slurm-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.out \
       $GENBASE/tree_gen/${RUN_JOBID}/slurm-output/
    exit $status
}
fail() { echo "ERROR: $*"; echo "hepmc and Herwig log are kept in $OUTDIR for a rerun with STAGE=process,GEN_JOBID=$RUN_JOBID"; finish 1; }

# ROOT file exists, opens, and (optionally) the given trees have entries
check_root() {   # check_root <file> [tree ...]
    python - "$@" <<'EOF'
import sys, uproot
path, trees = sys.argv[1], sys.argv[2:]
with uproot.open(path) as f:
    for t in trees:
        n = f[t].num_entries
        print(f"  {t}: {n} entries")
        if n <= 0:
            sys.exit(f"{t} is empty")
EOF
}

pyjetty_env() {
    module unload herwig_with_deps 2>/dev/null
    source /global/homes/b/blianggi/pyjetty_env.sh
}

# ---------------------------------------------------------------- preflight
# Fail in seconds (not after hours of Herwig) if the processing environment is broken
if [ "$STAGE" != "generate" ]; then
    ( pyjetty_env >/dev/null 2>&1; python -c "import pyhepmc, uproot, ROOT" ) \
        || { echo "ERROR: pyjetty env cannot import pyhepmc/uproot/ROOT"; finish 1; }
    echo "preflight OK: pyjetty env imports pyhepmc, uproot, ROOT"
fi

# ---------------------------------------------------------------- 1. generate
if [ "$STAGE" != "process" ]; then
    source /global/homes/b/blianggi/herwig_pyjetty_env.sh
    mkdir -p $OUTDIR
    cd $OUTDIR
    echo "Running Herwig7 with MPI switched on..."
    Herwig run $HERWIG_SCRIPT_MPI -d2 -N $NEVENTS_PER_FILE -s $SEED || fail "Herwig exited with an error"
    rm -f *-EvtGen.log
    [ -s "$HEPMC_FILE" ]      || fail "Herwig did not write $HEPMC_FILE"
    [ -s "$HERWIG_LOG_FILE" ] || fail "Herwig did not write $HERWIG_LOG_FILE"
    echo "generated: $HEPMC_FILE + log"
    if [ "$STAGE" == "generate" ]; then finish 0; fi
fi

# ---------------------------------------------------------------- 2. convert
pyjetty_env
which root

if [ ! -s "$HEPMC_FILE" ] && [ -s "$HEPMC_FILE.xz" ]; then
    echo "decompressing $HEPMC_FILE.xz"
    env -u LD_LIBRARY_PATH -u LD_PRELOAD xz -dk "$HEPMC_FILE.xz" || fail "could not decompress $HEPMC_FILE.xz"
fi
[ -s "$HEPMC_FILE" ]      || fail "no hepmc file $HEPMC_FILE"
[ -s "$HERWIG_LOG_FILE" ] || fail "no Herwig log $HERWIG_LOG_FILE (needed for the hard partons; regenerate this task)"

cd $GENERATION_DIR
# Remove any AnalysisResultsGen.root left by an earlier (crashed) attempt, so the checks
# below can only ever pass on a file written by THIS conversion.
rm -f $GEN_OUTPUT_DIR/AnalysisResultsGen.root
# hepmc2antuple_tn.py sometimes crashes in its teardown AFTER "file written" (segfault, or
# "double free or corruption" that then hangs until the 8 h limit; job 63294267: 825/4500 tasks).
# So: cap the conversion at CONVERT_TIMEOUT, and judge it by its output, not by its exit code.
CONVERT_TIMEOUT=${CONVERT_TIMEOUT:-2h}
timeout --kill-after=5m $CONVERT_TIMEOUT \
    srun process_convert_herwig_hepmc_perlmutter.sh $HEPMC_FILE $RUN_JOBID $SLURM_ARRAY_TASK_ID false true $HERWIG_LOG_FILE
CONVERT_RC=$?   # args above: D0_tree, JSE_tree, herwig log file
if [ $CONVERT_RC -ne 0 ]; then
    echo "WARNING: conversion exited with code $CONVERT_RC (124/137 = timed out); checking whether the output is complete anyway"
    # Crash after writing: accept only if every event made it into the file
    check_root $GEN_OUTPUT_DIR/AnalysisResultsGen.root PWGHF_TreeCreator/tree_ParentParton_jse PWGHF_TreeCreator/tree_Particle_jse \
        || fail "hepmc -> AnalysisResultsGen.root conversion failed (exit $CONVERT_RC), output missing or incomplete"
    NEV_OUT=$(python -c "import uproot,sys; print(uproot.open(sys.argv[1])['PWGHF_TreeCreator/tree_event_char'].num_entries)" \
        $GEN_OUTPUT_DIR/AnalysisResultsGen.root 2>/dev/null)
    [ "$NEV_OUT" == "$NEVENTS_PER_FILE" ] \
        || fail "conversion exited with $CONVERT_RC and tree_event_char has '$NEV_OUT' events, expected $NEVENTS_PER_FILE"
    echo "conversion crashed on exit but AnalysisResultsGen.root is complete ($NEV_OUT events): continuing"
fi
check_root $GEN_OUTPUT_DIR/AnalysisResultsGen.root PWGHF_TreeCreator/tree_ParentParton_jse \
    || fail "AnalysisResultsGen.root missing, unreadable or without hard partons"

# ---------------------------------------------------------------- 3. jets
cd $GEN_OUTPUT_DIR
echo "running jets script: $JETS_SCRIPT -i $GEN_OUTPUT_DIR/AnalysisResultsGen.root -c $CONFIG --output-dir $GEN_OUTPUT_DIR --ev-num-base $EVNUM_START"
python $JETS_SCRIPT -i $GEN_OUTPUT_DIR/AnalysisResultsGen.root -c $CONFIG --output-dir $GEN_OUTPUT_DIR --ev-num-base $EVNUM_START \
    || fail "herwig_make_jets.py failed"
[ -s $GEN_OUTPUT_DIR/JetsForAnalysis.parquet ] || fail "herwig_make_jets.py wrote no JetsForAnalysis.parquet"

# ---------------------------------------------------------------- 4. fastsim
mkdir -p ${FASTSIM_OUTPUT_DIR}
cd $FASTSIM_DIR
# eff_smear_run3.py = unmodified eff_smear.py flow with Run 3 (LHC26c5) efficiency
# and pT resolution (run3_fastsim_params_LHC26c5.root, from make_run3_fastsim_params.py).
# --ENC stores ParticleMCIndex (track -> generator particle), needed by fastsim_make_rms.py
python eff_smear_run3.py -i $GEN_OUTPUT_DIR/AnalysisResultsGen.root -o $FASTSIM_OUTPUT_DIR --seed $SEED --ENC \
    || fail "eff_smear_run3.py failed"
check_root $FASTSIM_OUTPUT_DIR/AnalysisResultsFastSim.root || fail "AnalysisResultsFastSim.root missing or unreadable"

# ---------------------------------------------------------------- 5. cleanup (everything above succeeded)
# xz from the system: the pyjetty env's LD_LIBRARY_PATH breaks it (liblzma version mismatch)
if [ "$KEEP_HEPMC" == "1" ]; then
    env -u LD_LIBRARY_PATH -u LD_PRELOAD xz -${XZ_LEVEL} -T0 -f "$HEPMC_FILE" \
        && echo "hepmc compressed to $HEPMC_FILE.xz" \
        || echo "WARNING: xz failed, hepmc left uncompressed: $HEPMC_FILE"
else
    rm -f "$HEPMC_FILE" "$HEPMC_FILE.xz" && echo "hepmc deleted (KEEP_HEPMC=0)"
fi
rm -f "$HERWIG_LOG_FILE" && echo "Herwig log removed (hard partons are in tree_ParentParton_jse)"

finish 0
