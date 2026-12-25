#! /bin/bash

#SBATCH --job-name="generatepythia_jse"
#SBATCH --nodes=1 --ntasks=1
#SBATCH --account=alice
#SBATCH --qos=shared
#SBATCH --constraint=cpu
#SBATCH --time=8:00:00
#SBATCH --array=1-4500
#SBATCH --exclude=nid004104,nid004160,nid004149
#SBATCH --output=/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/pythia/slurm-%A_%a.out
#SBATCH --mem=20GB

# =============================================================================
# PYTHIA 8 fast-simulation production for the generator-dependence systematic.
# Same layout, binning, statistics and downstream chain as the Herwig production
# (slurm_jse_herwig_generate_events_perlmutter.sh), so that
#     Herwig fast sim  vs  PYTHIA fast sim
# differ only in the generator. Based on analysis/slurm/pythia_hepmc_to_root_slurm.sh.
#
# Per array task:
#   1. generate  : pythia_gen_write_hepmc_jse.py -> hepmc/<JOB>/<bin>gev/<core>/
#                    pythia8.hepmc, hard_partons.txt (replaces the Herwig log), xsec.json
#   2. convert   : hepmc + hard_partons.txt -> tree_gen/<JOB>/.../AnalysisResultsGen.root
#                  (tree_Particle_gen, tree_Particle_jse, tree_ParentParton_jse, tree_event_char)
#   3. jets      : herwig_make_jets.py (generator-agnostic) -> tree_gen/<JOB>/.../{AnalysisResults.root,JetsForAnalysis.parquet}
#   4. fastsim   : eff_smear_run3.py --ENC -> tree_fastsim/<JOB>/.../AnalysisResultsFastSim.root
#   5. cleanup   : ONLY if 2-4 all succeeded: compress (or delete) the hepmc.
#                  hard_partons.txt and xsec.json are always kept (needed for the weights).
# Every step checks its output; on any failure the task stops (exit 1) and the
# hepmc is left untouched so the processing can be rerun with STAGE=process.
#
# Settings matched to Herwig (generation/herwig/config/<bin>/LHC_5360_MPI_jse.in):
#   sqrt(s) = 5360 GeV, hard QCD 2->2, MPI on (PYTHIA default Monash tune)
#   pT-hat bins: same 9 bins, pTHatMin = 0.8 x label, pTHatMax = next bin's min (last: open)
#                (Herwig: JetKtCut MinKT / MaxKT)
#   c*tau0 > 10 mm stable (Herwig: DecayHandler:MaxLifeTime 10*mm)
#   30000 events per file, 500 files per bin (4500 tasks)
#
# HOW TO RUN
#   One job (default):
#     sbatch slurm_jse_pythia_generate_events_perlmutter.sh
#   Two jobs:
#     sbatch --export=ALL,STAGE=generate slurm_jse_pythia_generate_events_perlmutter.sh     -> job id <GEN>
#     sbatch --export=ALL,STAGE=process,GEN_JOBID=<GEN> slurm_jse_pythia_generate_events_perlmutter.sh
#   Test first, then the rest into the SAME folders:
#     sbatch --array=1,4500 slurm_jse_pythia_generate_events_perlmutter.sh                  -> job id <ID>
#     sbatch --array=2-4499 --export=ALL,OUT_JOBID=<ID> slurm_jse_pythia_generate_events_perlmutter.sh
#
# AFTERWARDS (once all tasks are done), for the response matrices:
#   1. scale factors : python process/user/jse/extract_pythia_scalefactors.py <ID>
#                      -> process/user/jse/pythia_scale_factors_<ID>.json
#   2. file list     : ls .../pythiagen/tree_fastsim/<ID>/*gev/*/AnalysisResultsFastSim.root \
#                         > .../pythiagen/tree_fastsim/<ID>/fastsim_filelist.txt
#   3. RMs           : sbatch --export=ALL,SYSTEMATIC=generator,GENERATOR=pythia,GEN_JOBID=<ID> \
#                         --array=1-180 slurm_rms_etc_systematics.sh
#
# Options (--export=ALL,...):
#   STAGE      all | generate | process        (default all)
#   OUT_JOBID  write into the folders of this job id instead of a new one (STAGE=all/generate)
#   GEN_JOBID  job id whose hepmc to process   (required for STAGE=process)
#   XZ_LEVEL   xz compression level of the hepmc (default 6)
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

# Same bins as Herwig: label = jet-pT bin, pT-hat range [0.8 x label, 0.8 x next label)
JET_PTS=(10 20 40 60 80 100 120 150 200)
echo "Number of pT-hat bins: ${#JET_PTS[@]}"

NEVENTS_PER_FILE=30000
ECM=5360
TAU0MAX_MM=10

PT_BIN=$(( (SLURM_ARRAY_TASK_ID - 1) / 500 + 1 ))      # 500 files per pt hat bin
CORE_IN_BIN=$(( (SLURM_ARRAY_TASK_ID - 1) % 500 + 1 ))

CURRENT_PT=${JET_PTS[$((PT_BIN - 1))]}
PTHAT_MIN=$(( CURRENT_PT * 80 / 100 ))
if [ $PT_BIN -lt ${#JET_PTS[@]} ]; then
    PTHAT_MAX=$(( ${JET_PTS[$PT_BIN]} * 80 / 100 ))
else
    PTHAT_MAX=-1
fi
# unique seed per task (PYTHIA accepts 1 .. 900000000; max here ~1.35e8)
SEED=$(( (SLURM_ARRAY_TASK_ID - 1) * NEVENTS_PER_FILE + 1111 ))
EVNUM_START=$(( NEVENTS_PER_FILE * (CORE_IN_BIN - 1) ))

GENBASE=/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/generation/blianggi/pythiagen
OUTDIR="$GENBASE/hepmc/$RUN_JOBID/${CURRENT_PT}gev/$CORE_IN_BIN"
GEN_OUTPUT_DIR="$GENBASE/tree_gen/$RUN_JOBID/${CURRENT_PT}gev/$CORE_IN_BIN"
FASTSIM_OUTPUT_DIR="$GENBASE/tree_fastsim/$RUN_JOBID/${CURRENT_PT}gev/$CORE_IN_BIN"
HEPMC_FILE="$OUTDIR/pythia8.hepmc"
PARTON_FILE="$OUTDIR/hard_partons.txt"
XSEC_FILE="$OUTDIR/xsec.json"

GENERATION_DIR=/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/generation
PYTHIA_SCRIPT=$GENERATION_DIR/pythia8/pythia_gen_write_hepmc_jse.py
JETS_SCRIPT=/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/process/user/jse/herwig_make_jets.py
FASTSIM_DIR=/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/process/user/fastsim
CONFIG=/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/config/jse/pp/configcuts_ptbin.yaml

echo "=============================================="
echo "STAGE: $STAGE   task $SLURM_ARRAY_TASK_ID -> ${CURRENT_PT} GeV bin (pT-hat $PTHAT_MIN - $PTHAT_MAX), core $CORE_IN_BIN, seed $SEED"
echo "hepmc:   $HEPMC_FILE"
echo "tree:    $GEN_OUTPUT_DIR"
echo "fastsim: $FASTSIM_OUTPUT_DIR"
echo "=============================================="

# Move this task's stdout next to the outputs; called on every exit path
finish() {
    local status=$1
    echo "=== task finished with status $status (STAGE=$STAGE) ==="
    mkdir -p $GENBASE/tree_gen/${RUN_JOBID}/slurm-output
    mv /global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/pythia/slurm-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.out \
       $GENBASE/tree_gen/${RUN_JOBID}/slurm-output/
    exit $status
}
fail() { echo "ERROR: $*"; echo "hepmc kept in $OUTDIR for a rerun with STAGE=process,GEN_JOBID=$RUN_JOBID"; finish 1; }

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

source /global/homes/b/blianggi/pyjetty_env.sh
python -c "import pythia8, pythiaext, pyhepmc, uproot, ROOT" \
    || { echo "ERROR: pyjetty env cannot import pythia8/pythiaext/pyhepmc/uproot/ROOT"; finish 1; }
echo "preflight OK"

# ---------------------------------------------------------------- 1. generate
if [ "$STAGE" != "process" ]; then
    mkdir -p $OUTDIR
    python $PYTHIA_SCRIPT -o $OUTDIR --nev $NEVENTS_PER_FILE --seed $SEED \
        --pthat-min $PTHAT_MIN --pthat-max $PTHAT_MAX --ecm $ECM --tau0max $TAU0MAX_MM \
        || fail "PYTHIA generation failed"
    [ -s "$HEPMC_FILE" ]  || fail "no $HEPMC_FILE"
    [ -s "$PARTON_FILE" ] || fail "no $PARTON_FILE"
    [ -s "$XSEC_FILE" ]   || fail "no $XSEC_FILE"
    echo "generated: $HEPMC_FILE + hard partons + xsec"
    if [ "$STAGE" == "generate" ]; then finish 0; fi
fi

# ---------------------------------------------------------------- 2. convert
if [ ! -s "$HEPMC_FILE" ] && [ -s "$HEPMC_FILE.xz" ]; then
    echo "decompressing $HEPMC_FILE.xz"
    env -u LD_LIBRARY_PATH -u LD_PRELOAD xz -dk "$HEPMC_FILE.xz" || fail "could not decompress $HEPMC_FILE.xz"
fi
[ -s "$HEPMC_FILE" ]  || fail "no hepmc file $HEPMC_FILE"
[ -s "$PARTON_FILE" ] || fail "no $PARTON_FILE (needed for tree_ParentParton_jse; regenerate this task)"

mkdir -p $GEN_OUTPUT_DIR
rm -f $GEN_OUTPUT_DIR/AnalysisResultsGen.root
cd $GENERATION_DIR
# same safeguard as for Herwig: hepmc2antuple_tn.py can crash in its teardown
# after writing the file -> cap the run time and judge by the output
CONVERT_TIMEOUT=${CONVERT_TIMEOUT:-2h}
timeout --kill-after=5m $CONVERT_TIMEOUT \
    python hepmc2antuple_tn.py -i $HEPMC_FILE -o $GEN_OUTPUT_DIR/AnalysisResultsGen.root \
        --hepmc 2 -g pythia --no-progress-bar --jse --pythia-partons $PARTON_FILE
CONVERT_RC=$?
check_root $GEN_OUTPUT_DIR/AnalysisResultsGen.root PWGHF_TreeCreator/tree_ParentParton_jse PWGHF_TreeCreator/tree_Particle_gen PWGHF_TreeCreator/tree_Particle_jse \
    || fail "hepmc -> AnalysisResultsGen.root conversion failed (exit $CONVERT_RC), output missing or incomplete"
NEV_OUT=$(python -c "import uproot,sys; print(uproot.open(sys.argv[1])['PWGHF_TreeCreator/tree_event_char'].num_entries)" \
    $GEN_OUTPUT_DIR/AnalysisResultsGen.root 2>/dev/null)
[ "$NEV_OUT" == "$NEVENTS_PER_FILE" ] \
    || fail "tree_event_char has '$NEV_OUT' events, expected $NEVENTS_PER_FILE (conversion exit $CONVERT_RC)"
[ $CONVERT_RC -ne 0 ] && echo "conversion exited with $CONVERT_RC but AnalysisResultsGen.root is complete ($NEV_OUT events): continuing"

# ---------------------------------------------------------------- 3. jets
cd $GEN_OUTPUT_DIR
python $JETS_SCRIPT -i $GEN_OUTPUT_DIR/AnalysisResultsGen.root -c $CONFIG --output-dir $GEN_OUTPUT_DIR --ev-num-base $EVNUM_START \
    || fail "herwig_make_jets.py failed"
[ -s $GEN_OUTPUT_DIR/JetsForAnalysis.parquet ] || fail "herwig_make_jets.py wrote no JetsForAnalysis.parquet"

# ---------------------------------------------------------------- 4. fastsim
mkdir -p ${FASTSIM_OUTPUT_DIR}
cd $FASTSIM_DIR
python eff_smear_run3.py -i $GEN_OUTPUT_DIR/AnalysisResultsGen.root -o $FASTSIM_OUTPUT_DIR --seed $SEED --ENC \
    || fail "eff_smear_run3.py failed"
check_root $FASTSIM_OUTPUT_DIR/AnalysisResultsFastSim.root || fail "AnalysisResultsFastSim.root missing or unreadable"

# ---------------------------------------------------------------- 5. cleanup (everything above succeeded)
if [ "$KEEP_HEPMC" == "1" ]; then
    env -u LD_LIBRARY_PATH -u LD_PRELOAD xz -${XZ_LEVEL} -T0 -f "$HEPMC_FILE" \
        && echo "hepmc compressed to $HEPMC_FILE.xz" \
        || echo "WARNING: xz failed, hepmc left uncompressed: $HEPMC_FILE"
else
    rm -f "$HEPMC_FILE" "$HEPMC_FILE.xz" && echo "hepmc deleted (KEEP_HEPMC=0)"
fi

finish 0
