#!/bin/bash
#SBATCH --job-name=psmc_bootstrap_m2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=96:00:00
#SBATCH --partition=compute
#SBATCH --array=1-100%20
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%A_%a.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%A_%a.err


# ================================================================
# PSMC bootstrap - alternative parameterization
#
# input:
#   Illumina-derived diploid consensus
#   Repeat-masked
#   17 autosomes
#   Depth filter: 4-24x
#   Existing split PSMCFA from M1 bootstrap
#
# bootstrap replicates:
#   100
#
# parameterization:
#   -N500
#   -t15
#   -r5
#   -p "2+2+25*2+4+6"
#
# alternative parameterization was selected based on:
#   elimination of the extreme population-size peak inferred in the initial model (M1)
#   agreement with M3 in major demographic trends
#   fewer free parameters than M3
#   sufficient recombination support across all 29 parameters
#   relative stability of recent Ne estimates
#
# -b: resample split genomic segments with replacement
#
# each SLURM array task performs one independent bootstrap replicate
# ================================================================

# 1. activate environment
source /home/yshin/mendel-nas1/miniconda3/etc/profile.d/conda.sh
conda activate psmc

export LC_ALL=C
set -euo pipefail

# 2. paths
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/demography_PSMC"
INPUT="${PROJECT}/04_bootstrap/AMNH_21010.autosomes.dp4-24.repeatmasked.split.psmcfa"

BOOTDIR="${PROJECT}/07_bootstrap_m2"
OUTDIR="${BOOTDIR}/replicates"
QCDIR="${BOOTDIR}/qc"

mkdir -p "${OUTDIR}" "${QCDIR}"

# 3. replicate ID and analytical parameters
REP=$(printf "%03d" "${SLURM_ARRAY_TASK_ID}")

N_ITER=500
MAX_TIME=15
TR_RATIO=5
PATTERN="2+2+25*2+4+6"

OUTPUT="${OUTDIR}/bootstrap_${REP}.psmc"
QC="${QCDIR}/bootstrap_${REP}.qc.tsv"

TMP=$(mktemp "${OUTDIR}/bootstrap_${REP}.psmc.tmp.XXXXXX")

trap 'rm -f "${TMP}"' EXIT

# 4. check software and input
command -v psmc

if [[ ! -s "${INPUT}" ]]; then
    echo "ERROR: split PSMCFA missing or empty:"
    echo "${INPUT}"
    exit 1
fi

# 5. report configuration
echo "============================================================"
echo "PSMC alternative parameterization bootstrap replicate ${REP}"
echo "============================================================"
echo "Input:           ${INPUT}"
echo "Output:          ${OUTPUT}"
echo "Iterations:      ${N_ITER}"
echo "Initial max_t:   ${MAX_TIME}"
echo "Theta/rho:       ${TR_RATIO}"
echo "Pattern:         ${PATTERN}"
echo "============================================================"

date

# 6. run bootstrap PSMC
psmc \
    -N "${N_ITER}" \
    -t "${MAX_TIME}" \
    -r "${TR_RATIO}" \
    -b \
    -p "${PATTERN}" \
    -o "${TMP}" \
    "${INPUT}"

# 7. validate output
test -s "${TMP}"

grep -Fq "pattern:${PATTERN}," "${TMP}"
grep -Fq "n_iterations:${N_ITER}, skip:1, max_t:${MAX_TIME}, theta/rho:${TR_RATIO}" "${TMP}"

FINAL_RD=$(awk '$1=="RD" {rd=$2} END {print rd}' "${TMP}")

if [[ "${FINAL_RD}" -ne "${N_ITER}" ]]; then
    echo "ERROR: bootstrap replicate did not reach iteration ${N_ITER}"
    echo "Final RD: ${FINAL_RD}"
    exit 1
fi

if [[ "$(tail -n 1 "${TMP}")" != "//" ]]; then
    echo "ERROR: incomplete bootstrap output"
    exit 1
fi

mv "${TMP}" "${OUTPUT}"

# 8. convergence and interval-specific recombination support
awk -v rep="${REP}" '
    $1=="RD" {rd=$2}
    $1=="LK" {prev_lk=lk; lk=$2}
    $1=="TR" {theta=$2; rho=$3}
    $1=="MT" {mt=$2}
    $1=="MM" && /n_recomb:/ {n_recomb=$NF}

    $1=="RS" && (rd==20 || rd==500) {
        i=$2

        if      (i<2)  g=1
        else if (i<4)  g=2
        else if (i<54) g=3+int((i-4)/2)
        else if (i<58) g=28
        else           g=29

        support[rd,g]+=$5
    }

    END {
        min20=support[20,1]
        min500=support[500,1]

        pass20=0
        pass500=0

        for (g=1; g<=29; g++) {
            if (support[20,g]<min20) min20=support[20,g]
            if (support[500,g]<min500) min500=support[500,g]

            if (support[20,g]>=10) pass20++
            if (support[500,g]>=10) pass500++
        }

        printf "replicate\tfinal_iteration\tfinal_LK\tLK_delta\ttheta0\trho0\tmax_t\tn_recomb\tmin_support20\tmin_support500\tsupported_parameters20\tsupported_parameters500\n"

        printf "%s\t%d\t%.9f\t%.9f\t%s\t%s\t%s\t%s\t%.6f\t%.6f\t%d\t%d\n",
            rep, rd, lk, lk-prev_lk, theta, rho, mt, n_recomb,
            min20, min500, pass20, pass500
    }
' "${OUTPUT}" > "${QC}"

# 9. final report
echo
echo "============================================================"
echo "Alternative parameterization bootstrap ${REP} completed"
echo "============================================================"

cat "${QC}"

echo
ls -lh "${OUTPUT}"

date

echo "============================================================"