#!/bin/bash
#SBATCH --job-name=omark_funpred_v2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --time=24:00:00
#SBATCH --partition=compute
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err


# ============================================================
# OMArk assessment of G. ussuriensis proteome
#
# annotation: funannotate predict v2
# expected protein sequences: 29623
#
# OMArk version: 0.5.0
# OMAmer version: 2.1.0
# OMA database: LUCA.h5 (May 2026)
#
# purpose:
#   assess proteome completeness, taxonomic consistency,
#   protein fragmentation and potential overprediction
#   prior to finalizing structural genome annotation
# ============================================================


# activate environment
source ~/.bash_profile
conda activate omark

set -euo pipefail


#####  directories and settings

# project directory
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"

# input proteome
INDIR="${PROJECT}/annotation/funannotate_v2/predict_results"
PROT="${INDIR}/Gloydius_ussuriensis_AMNH_21010.proteins.fa"

# output directory
OUTDIR="${PROJECT}/annotation/annotation_qc/funannotate_v2/omark"

# OMAmer reference database
DBDIR="/home/yshin/mendel-nas1/omark_db/May2026"
DB="${DBDIR}/LUCA.h5"

# species and output prefix
SPECIES="Gloydius_ussuriensis_funannotate_v2"

MAPPING="${OUTDIR}/${SPECIES}.omamer"
RESULTS="${OUTDIR}/${SPECIES}"

EXPECTED_PROTEINS=29623
THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "${OUTDIR}"


#####  sanity check == check input proteome
echo
echo "============================================================"
echo "Checking input proteome"
echo "============================================================"

if [[ ! -s "${PROT}" || ! -r "${PROT}" ]]; then

    echo "ERROR: Empty or unreadable protein FASTA"
    echo "${PROT}"

    exit 1

fi

NPROT=$(grep -c '^>' "${PROT}")

echo "Input proteome: ${PROT}"
echo "Number of proteins: ${NPROT}"
echo "Expected proteins: ${EXPECTED_PROTEINS}"

if [[ "${NPROT}" -ne "${EXPECTED_PROTEINS}" ]]; then

    echo "ERROR: Unexpected number of protein sequences"

    exit 1

fi


# check for duplicated FASTA identifiers
DUPLICATES=$(awk '/^>/ {sub(/^>/,"",$1); print $1}' "${PROT}" | sort | uniq -d | wc -l)

echo "Duplicated protein identifiers: ${DUPLICATES}"

if [[ "${DUPLICATES}" -ne 0 ]]; then

    echo "ERROR: Duplicated protein identifiers detected"

    exit 1

fi

echo "Input proteome check passed"


#####  check OMAmer database

echo
echo "============================================================"
echo "Checking OMAmer reference database"
echo "============================================================"

if [[ ! -s "${DB}" || ! -r "${DB}" ]]; then

    echo "ERROR: OMAmer database not found or unreadable"
    echo "${DB}"

    exit 1

fi

ls -lh "${DB}"

echo "Database release: May 2026"
echo "Threads: ${THREADS}"

echo
echo "Software versions:"

conda list | grep -Ei 'omark|omamer'

conda list --explicit > "${OUTDIR}/conda_environment.txt"

md5sum "${PROT}" > "${OUTDIR}/input_proteome.md5"


#####  run OMAmer

echo
echo "============================================================"
echo "Running OMAmer protein family assignment"
echo "============================================================"

echo "Start time: $(date)"


# preserve results from previous attempts
if [[ -f "${MAPPING}" ]]; then

    mv "${MAPPING}" "${MAPPING}.previous.$(date +%Y%m%d_%H%M%S)"

fi


# assign proteins to hierarchical orthologous groups
omamer search \
    --db "${DB}" \
    --query "${PROT}" \
    --out "${MAPPING}" \
    -t "${THREADS}"


# verify OMAmer output
if [[ ! -s "${MAPPING}" ]]; then

    echo "ERROR: OMAmer output missing or empty"

    exit 1

fi

echo
echo "OMAmer completed successfully"
echo "End time: $(date)"

ls -lh "${MAPPING}"


#####  run OMArk
echo
echo "============================================================"
echo "Running OMArk proteome quality assessment"
echo "============================================================"

echo "Start time: $(date)"


# preserve results from previous attempts
if [[ -d "${RESULTS}" ]]; then

    mv "${RESULTS}" "${RESULTS}.previous.$(date +%Y%m%d_%H%M%S)"

fi

mkdir -p "${RESULTS}"


# assess proteome quality
omark \
    -f "${MAPPING}" \
    -d "${DB}" \
    -o "${RESULTS}" \
    -of "${PROT}" \
    -v


#####  verify OMArk output
echo
echo "============================================================"
echo "Checking OMArk results"
echo "============================================================"

shopt -s nullglob

SUMMARIES=("${RESULTS}"/*_detailed_summary.txt)
MACHINE_SUMMARIES=("${RESULTS}"/*.sum)

if [[ ${#SUMMARIES[@]} -eq 0 || ${#MACHINE_SUMMARIES[@]} -eq 0 ]]; then

    echo "ERROR: Expected OMArk summary files not found"

    exit 1

fi

for FILE in "${SUMMARIES[@]}" "${MACHINE_SUMMARIES[@]}"; do

    if [[ ! -s "${FILE}" ]]; then

        echo "ERROR: Empty summary file: ${FILE}"

        exit 1

    fi

done

echo "OMArk output check passed"


#####  print final results
echo
echo "============================================================"
echo "OMArk detailed summary"
echo "============================================================"

for FILE in "${SUMMARIES[@]}"; do

    echo "${FILE}"
    cat "${FILE}"

done


echo
echo "============================================================"
echo "OMArk machine-readable summary"
echo "============================================================"

for FILE in "${MACHINE_SUMMARIES[@]}"; do

    echo "${FILE}"
    cat "${FILE}"

done


echo
echo "============================================================"
echo "Output files"
echo "============================================================"

ls -lh "${RESULTS}"

touch "${RESULTS}/.completed"

echo
echo "============================================================"
echo "OMArk proteome assessment completed successfully"
echo "End time: $(date)"
echo "============================================================"