#!/bin/bash
#SBATCH --job-name=omark_no_genemark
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
# excluded predictors: GeneMark, SNAP, and GlimmerHMM
# expected protein sequences: 22226
#
# OMArk version: 0.5.0
# OMAmer version: 2.1.0
# OMA database: LUCA.h5 (May 2026)
#
# purpose:
#   assess proteome completeness, taxonomic consistency,
#   protein fragmentation and potential overprediction
#   and compare with the GeneMark-inclusive annotation
# ============================================================

# activate environment
source ~/.bash_profile
conda activate omark

set -euo pipefail

#####  directories and settings
# project directory
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"

# input proteome
INDIR="${PROJECT}/annotation/funannotate_v2_no_genemark/predict_results"
PROT="${INDIR}/Gloydius_ussuriensis_AMNH_21010.proteins.fa"

# output directory
OUTDIR="${PROJECT}/annotation/annotation_qc/funannotate_v2_no_genemark/omark"

# OMAmer reference database
DBDIR="/home/yshin/mendel-nas1/omark_db/May2026"
DB="${DBDIR}/LUCA.h5"

# species and output prefix
SPECIES="Gloydius_ussuriensis_funannotate_v2_no_genemark"
MAPPING="${OUTDIR}/${SPECIES}.omamer"
RESULTS="${OUTDIR}/${SPECIES}"
THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "${OUTDIR}" "${RESULTS}"

#####  run OMAmer
echo "============================================================"
echo "Running OMAmer protein family assignment"
echo "============================================================"

echo "Input proteome: ${PROT}"
echo "Number of proteins: $(grep -c '^>' "${PROT}")"
echo "Start time: $(date)"

omamer search \
    --db "${DB}" \
    --query "${PROT}" \
    --out "${MAPPING}" \
    -t "${THREADS}"

echo "OMAmer completed: $(date)"

#####  run OMArk
echo
echo "============================================================"
echo "Running OMArk proteome quality assessment"
echo "============================================================"

omark \
    -f "${MAPPING}" \
    -d "${DB}" \
    -o "${RESULTS}" \
    -of "${PROT}" \
    -v

echo "OMArk completed: $(date)"

#####  print final results
echo
echo "============================================================"
echo "OMArk detailed summary"
echo "============================================================"

cat "${RESULTS}"/*_detailed_summary.txt

echo
echo "============================================================"
echo "OMArk machine-readable summary"
echo "============================================================"

cat "${RESULTS}"/*.sum

echo
echo "Output directory: ${RESULTS}"
echo "End time: $(date)"
echo "OMArk proteome assessment completed successfully"