#!/bin/bash
#SBATCH --job-name=psmc_param_test_hap
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=100G
#SBATCH --time=96:00:00
#SBATCH --partition=compute
#SBATCH --array=1-3
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err


# ================================================================
# PSMC parameterization experiment
#
# Input:
#   Haplotype-derived, repeat-masked autosomal PSMCFA
#   14 autosomes
#   6,252,711 callable bins
#   1,528,568 heterozygous bins
#
# Models:
#   M1: 4+25*2+4+6
#   M2: 2+2+25*2+4+6
#   M3: 1+1+1+1+25*2+4+6
#
# Hold all other analytical parameters constant.
# No bootstrap resampling
# ================================================================


# 1. activate conda environment

source /home/yshin/mendel-nas1/miniconda3/etc/profile.d/conda.sh
conda activate psmc

export LC_ALL=C
set -euo pipefail

# 2. directories and shared input

PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
WORK="${PROJECT}/demography_PSMC_param_test"

INPUT="${WORK}/03_consensus"
OUT="${WORK}/04_psmc"

PREFIX="AMNH_21010.haplotypes.autosomes"
PSMCFA="${INPUT}/${PREFIX}.psmcfa"

mkdir -p "${OUT}"


# 3. define model-specific parameterization

case "${SLURM_ARRAY_TASK_ID}" in
    1)
        MODEL="M1_baseline"
        PATTERN="4+25*2+4+6"
        ;;
    2)
        MODEL="M2_intermediate"
        PATTERN="2+2+25*2+4+6"
        ;;
    3)
        MODEL="M3_high_resolution"
        PATTERN="1+1+1+1+25*2+4+6"
        ;;
    *)
        echo "ERROR: Invalid array task ID"
        exit 1
        ;;
esac


# 4. shared analytical parameters

N_ITER=500
MAX_TIME=15
TR_RATIO=5

RESULT="${OUT}/${MODEL}.psmc"


# 5. validate shared input
# Verify that every model uses the same validated PSMCFA

command -v psmc
test -s "${PSMCFA}"

(
    cd "${INPUT}"
    sha256sum -c "${PREFIX}.psmcfa.sha256"
)

[[ "$(grep -c '^>' "${PSMCFA}")" -eq 14 ]]


# 6. report model configuration

echo "===== PSMC MODEL CONFIGURATION ====="
echo "Individual: AMNH_21010"
echo "Model: ${MODEL}"
echo "Pattern: ${PATTERN}"
echo "EM iterations: ${N_ITER}"
echo "Maximum scaled time: ${MAX_TIME}"
echo "Initial theta/rho ratio: ${TR_RATIO}"
echo "Input: ${PSMCFA}"
echo "Output: ${RESULT}"
echo "Bootstrap: No"

date


# 7. run PSMC
# Remove previous outputs belonging only to the current model

rm -f "${RESULT}" "${RESULT}.tmp"

psmc \
    -N "${N_ITER}" \
    -t "${MAX_TIME}" \
    -r "${TR_RATIO}" \
    -p "${PATTERN}" \
    -o "${RESULT}.tmp" \
    "${PSMCFA}"


# 8. validate completion
# Confirm that all 500 EM iterations were completed

test -s "${RESULT}.tmp"

LAST_RD=$(awk '$1=="RD" {rd=$2} END {print rd}' "${RESULT}.tmp")

[[ "${LAST_RD}" == "${N_ITER}" ]]
[[ "$(tail -n 1 "${RESULT}.tmp")" == "//" ]]

mv "${RESULT}.tmp" "${RESULT}"


# 9. report final model statistics

echo
echo "===== FINAL MODEL STATISTICS ====="

awk '
    $1=="RD" {rd=$2}
    $1=="LK" {lk=$2}
    $1=="TR" {theta=$2; rho=$3}

    END {
        print "Final iteration:", rd
        print "Final log-likelihood:", lk
        print "Final theta:", theta
        print "Final rho:", rho
    }
' "${RESULT}"

ls -lh "${RESULT}"

echo
echo "===== ${MODEL} COMPLETE ====="

date