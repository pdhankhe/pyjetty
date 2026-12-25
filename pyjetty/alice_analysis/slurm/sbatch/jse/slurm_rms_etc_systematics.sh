#!/bin/bash

#SBATCH --job-name="RMs_syst"
#SBATCH --nodes=1 --ntasks=1
#SBATCH --account=alice
#SBATCH --qos=shared
#SBATCH --constraint=cpu
#SBATCH --time=12:00:00
#SBATCH --array=1-715
#SBATCH --exclude=nid004104,nid004160,nid004149
#SBATCH --output=/global/cfs/projectdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/jse/slurm-%A_%a.out
#SBATCH --mem=20GB


# THIS IS FOR PERLMUTTER!!!

# =============================================================================
# Systematic-variation version of slurm_rms_etc.sh
# =============================================================================
# Runs the same find-jets + response-matrix chain as the nominal
# slurm_rms_etc.sh, for exactly ONE systematic per submission, into its own
# output tree (the nominal response files are never touched):
#
#   .../jse/rms_syst/<SYST_DIR>/<SLURM_ARRAY_JOB_ID>/<subpath>/
#
# hadd_manual_rms_forunfolding.py is then run on that directory, exactly as
# for the nominal sample.
#
# -----------------------------------------------------------------------------
# HOW TO SUBMIT: choose ONE systematic with SYSTEMATIC (required, no default)
# -----------------------------------------------------------------------------
#
#   trkeff    Single-track efficiency: randomly rejects detector-level tracks
#             (pT-dependent probability) BEFORE jet finding.
#             Options: SEED (default 1)
#               sbatch --export=ALL,SYSTEMATIC=trkeff slurm_rms_etc_systematics.sh
#               sbatch --export=ALL,SYSTEMATIC=trkeff,SEED=2 slurm_rms_etc_systematics.sh
#             -> rms_syst/trkeff_s1/
#
#   paireff   Track-pair efficiency: nominal jet finding, then detector-level
#             EEC pairs with |deta| < PAIR_DETA_CUT and/or |dphi*| < PAIR_DPHI_CUT
#             are rejected in make_rms_etc.py (with both cuts on, a pair is
#             rejected only if it is inside BOTH windows; dphi* uses the track
#             charges and the run's field polarity from run_polarity.py).
#             Options: PAIR_DETA_CUT (default 0.008), PAIR_DPHI_CUT (default off);
#                      set a cut to empty to turn it off.
#               sbatch --export=ALL,SYSTEMATIC=paireff slurm_rms_etc_systematics.sh
#               sbatch --export=ALL,SYSTEMATIC=paireff,PAIR_DPHI_CUT=0.01 slurm_rms_etc_systematics.sh
#             -> rms_syst/paireff_deta0p008/   (or paireff_dphi0p01_deta0p008/)
#
#   generator Generator dependence: fast simulation (eff_smear_run3.py --ENC)
#             of Herwig or PYTHIA, made by
#               herwig: slurm_jse_herwig_generate_events_perlmutter.sh
#               pythia: slurm_jse_pythia_generate_events_perlmutter.sh
#             -> fastsim_make_rms.py, which finds jets like anchmc_find_jets.py
#             and makes the response matrices with make_rms_etc.py's code.
#             Options: GENERATOR (herwig | pythia, default herwig)
#                      GEN_JOBID (required): job id of the generator production
#                        (HERWIG_JOBID is still accepted for GENERATOR=herwig)
#                      SCALE_JSON (default: jse/<GENERATOR>_scale_factors_<GEN_JOBID>.json,
#                        from extract_herwig_scalefactors.py / extract_pythia_scalefactors.py):
#                        pT-hat bin weights
#             Needs a list of the fast-sim files, made once before submitting:
#               ls .../<GENERATOR>gen/tree_fastsim/<GEN_JOBID>/*gev/*/AnalysisResultsFastSim.root \
#                  > .../<GENERATOR>gen/tree_fastsim/<GEN_JOBID>/fastsim_filelist.txt
#               sbatch --export=ALL,SYSTEMATIC=generator,GENERATOR=herwig,GEN_JOBID=<id> --array=1-180 slurm_rms_etc_systematics.sh
#               sbatch --export=ALL,SYSTEMATIC=generator,GENERATOR=pythia,GEN_JOBID=<id> --array=1-180 slurm_rms_etc_systematics.sh
#             (--array: 4500 files / 25 per task = 180 tasks)
#             -> rms_syst/generator_<GENERATOR><GEN_JOBID>/
#             NOTE: the generator systematic is Herwig fast sim vs PYTHIA fast
#             sim (same eff_smear_run3.py), NOT Herwig fast sim vs the nominal
#             full-simulation response.
#
# To add a new systematic, add one block to the `case` statement below that
# sets FINDJETS_ARGS, PARQUET_NAME, RM_ARGS and SYST_DIR (and FILELIST if it
# uses a different MC sample), and document it above.
# =============================================================================

SYSTEMATIC=${SYSTEMATIC:-}

# Defaults shared by all systematics (a block below may override them)
FILELIST=/global/cfs/cdirs/alice/blianggi/mypyjetty/jse/LHC24ppRefMC_filelist.txt #17516 files
FINDJETS_ARGS=""               # extra args for anchmc_find_jets.py
PARQUET_NAME="jets_out.parquet" # parquet name anchmc_find_jets.py writes
RM_ARGS=""                     # extra args for make_rms_etc.py

case "$SYSTEMATIC" in

    trkeff)
        SEED=${SEED:-1}
        FINDJETS_ARGS="--variation trkeff --seed $SEED"
        PARQUET_NAME="jets_out_var-trkeff_s${SEED}.parquet"   # auto-tagged by anchmc_find_jets.py
        SYST_DIR="trkeff_s${SEED}"
        ;;

    paireff)
        PAIR_DETA_CUT=${PAIR_DETA_CUT-0.008}
        PAIR_DPHI_CUT=${PAIR_DPHI_CUT-}
        SYST_DIR="paireff"
        if [ -n "$PAIR_DPHI_CUT" ]; then
            RM_ARGS="$RM_ARGS --pair-dphi-cut $PAIR_DPHI_CUT"
            SYST_DIR="${SYST_DIR}_dphi${PAIR_DPHI_CUT//./p}"
        fi
        if [ -n "$PAIR_DETA_CUT" ]; then
            RM_ARGS="$RM_ARGS --pair-deta-cut $PAIR_DETA_CUT"
            SYST_DIR="${SYST_DIR}_deta${PAIR_DETA_CUT//./p}"
        fi
        if [ -z "$RM_ARGS" ]; then
            echo "ERROR: SYSTEMATIC=paireff but PAIR_DETA_CUT and PAIR_DPHI_CUT are both empty."
            exit 1
        fi
        ;;

    generator)
        GENERATOR=${GENERATOR:-herwig}
        case "$GENERATOR" in
            herwig|pythia) ;;
            *) echo "ERROR: unknown GENERATOR='$GENERATOR' (herwig | pythia)"; exit 1 ;;
        esac
        GEN_JOBID=${GEN_JOBID:-${HERWIG_JOBID:-}}
        if [ -z "$GEN_JOBID" ]; then
            echo "ERROR: SYSTEMATIC=generator needs GEN_JOBID (job id of the $GENERATOR production)."
            exit 1
        fi
        FASTSIM_BASE=/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/generation/blianggi/${GENERATOR}gen/tree_fastsim/${GEN_JOBID}
        FILELIST=${FASTSIM_BASE}/fastsim_filelist.txt
        if [ ! -f "$FILELIST" ]; then
            echo "ERROR: $FILELIST not found. Make it once before submitting:"
            echo "  ls ${FASTSIM_BASE}/*gev/*/AnalysisResultsFastSim.root > $FILELIST"
            exit 1
        fi
        SCALE_JSON=${SCALE_JSON:-/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/process/user/jse/${GENERATOR}_scale_factors_${GEN_JOBID}.json}
        if [ ! -f "$SCALE_JSON" ]; then
            echo "ERROR: scale factors $SCALE_JSON not found (run extract_${GENERATOR}_scalefactors.py for job ${GEN_JOBID})."
            exit 1
        fi
        SYST_DIR="generator_${GENERATOR}${GEN_JOBID}"
        ;;

    "")
        echo "ERROR: no systematic chosen. Submit with exactly one, e.g."
        echo "  sbatch --export=ALL,SYSTEMATIC=trkeff slurm_rms_etc_systematics.sh"
        echo "Available: trkeff, paireff, generator"
        exit 1
        ;;

    *)
        echo "ERROR: unknown SYSTEMATIC='$SYSTEMATIC'. Choose ONE of: trkeff, paireff, generator"
        exit 1
        ;;
esac

# OUTJOBID (optional): write into an existing job directory instead of a new one,
# e.g. to rerun failed array tasks of job 63022360:
#   sbatch --export=ALL,SYSTEMATIC=paireff,PAIR_DPHI_CUT=0.01,OUTJOBID=63022360 --array=297-348 slurm_rms_etc_systematics.sh
OUTJOBID=${OUTJOBID:-$SLURM_ARRAY_JOB_ID}
OUTBASE=/global/cfs/projectdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/jse/rms_syst/${SYST_DIR}/${OUTJOBID}

echo "=============================================="
echo "SYSTEMATIC:          $SYSTEMATIC"
echo "find-jets args:      $FINDJETS_ARGS"
echo "response-matrix args:$RM_ARGS"
echo "output:              $OUTBASE"
echo "=============================================="

NUM_FILES_PER_JOB=25
TOTAL_FILES=$(wc -l < "$FILELIST")


# Load environment
source /global/homes/b/blianggi/pyjetty_env.sh

TASK_ID=$(( SLURM_ARRAY_TASK_ID - 1 ))
START=$(( TASK_ID * NUM_FILES_PER_JOB + 1 ))
STOP=$(( START + NUM_FILES_PER_JOB - 1 ))
if [ "$STOP" -gt "$TOTAL_FILES" ]; then
    STOP=$TOTAL_FILES
fi
echo "START:" $START "STOP:" $STOP

FINDJETS_SCRIPT=/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/process/user/jse/anchmc_find_jets.py
RM_SCRIPT=/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/process/user/jse/make_rms_etc.py
FASTSIM_RM_SCRIPT=/global/cfs/cdirs/alice/blianggi/mypyjetty/pyjetty/pyjetty/alice_analysis/process/user/jse/fastsim_make_rms.py
PTHAT_OUTLIER_FACTOR=4.0

# from my testing, takes <5 minutes each to run
for i in $(seq "$START" "$STOP")
do

    # Define input/output directories
    INFILE=$(sed -n "${i}p" "$FILELIST")
    OUTPUT_SUBDIR=$(echo "$INFILE" | awk -F/ '{print $(NF-3)"/"$(NF-2)"/"$(NF-1)}')
    OUTDIR="${OUTBASE}/${OUTPUT_SUBDIR}"
    echo "INFILE:" $INFILE "OUTDIR:" $OUTDIR
    mkdir -p $OUTDIR

    cd $OUTDIR
    echo $PWD

    echo "Processing line $i: $INFILE w/ pt-hat outlier factor of $PTHAT_OUTLIER_FACTOR ($SYSTEMATIC)"

    if [ "$SYSTEMATIC" == "generator" ]; then
        # Herwig / PYTHIA fast sim: find jets + response matrices in one step.
        # Weight = scale factor of this file's pT-hat bin (path .../<N>gev/...);
        # pT-hat per event comes from the matching generator-level file.
        PTHAT_BIN=$(echo "$INFILE" | grep -oE '/[0-9]+gev/' | tr -dc '0-9')
        WEIGHT=$(python -c "import json,sys; print(json.load(open(sys.argv[1]))[sys.argv[2]]['scale_f_nb_per_event'])" "$SCALE_JSON" "$PTHAT_BIN")
        GENFILE=${INFILE/tree_fastsim/tree_gen}
        GENFILE=${GENFILE/AnalysisResultsFastSim.root/AnalysisResultsGen.root}
        echo "pT-hat bin: $PTHAT_BIN GeV, weight: $WEIGHT, generator file: $GENFILE"
        python $FASTSIM_RM_SCRIPT $INFILE --gen-file $GENFILE --weight $WEIGHT \
               --pthat-outlier-factor $PTHAT_OUTLIER_FACTOR -o $OUTDIR/response.root $RM_ARGS
    else
        # Find jets
        python $FINDJETS_SCRIPT $INFILE --pthat-outlier-factor $PTHAT_OUTLIER_FACTOR $FINDJETS_ARGS

        # Process jets, make response matrices
        python $RM_SCRIPT $OUTDIR/$PARQUET_NAME --corr-rootfile $INFILE $RM_ARGS
    fi

    # paireff: make_rms_etc.py inserts the pair-cut tag into its output names;
    # rename to the standard names so hadd_manual_rms_forunfolding.py finds
    # them (the directory already carries the tag):
    #   response_pair<...>_zcut0p1.root                -> response_zcut0p1.root
    #   response_pair<...>_zcut0p1_ptdifferential.root -> response_zcut0p1_ptdifferential.root
    if [ "$SYSTEMATIC" == "paireff" ]; then
        for f in response_pair*_zcut*.root; do
            [ -e "$f" ] && mv -v "$f" "response_zcut${f##*_zcut}"
        done
    fi

done

# Move stdout to appropriate folder
cd ${OUTBASE}/
mkdir -p slurm-output
mv /global/cfs/projectdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/jse/slurm-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.out slurm-output/
