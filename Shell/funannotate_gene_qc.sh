#!/bin/bash
#SBATCH --job-name=funannotate_gene_qc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --partition=compute
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err


# ============================================================
# retrospective gene-level QC of funannotate predict v2
#
# purpose:
#   investigate potential sources of overprediction and
#   gene fragmentation using existing prediction outputs
#
# analyses:
#   1) predictor-specific coding structure concordance
#   2) transcript alignment support
#   3) protein alignment support
#   4) repeat overlap
#   5) gene structure statistics
#   6) OMArk classifications
#   7) Compleasm assignments
#
# no new gene prediction or sequence alignment is performed
# no gene models are modified or removed
# ============================================================


# activate environment
source ~/.bash_profile
conda activate funannotate

set -euo pipefail


#####  directories and settings

# project directory
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"

# annotation directory
ANNOT="${PROJECT}/annotation/funannotate_v2"

# annotation QC directory
QC="${PROJECT}/annotation/annotation_qc/funannotate_v2"

# python script
SCRIPT="${PROJECT}/scripts/Python/funannotate_gene_qc.py"

# output directory
OUTDIR="${QC}/gene_level_qc"

#####  run gene-level annotation quality assessment
echo
echo "============================================================"
echo "Starting retrospective gene-level QC"
echo "============================================================"

echo "Start time: $(date)"

python -u "${SCRIPT}" \
    --annotation "${ANNOT}" \
    --qc "${QC}" \
    --out "${OUTDIR}" \
    --expected-proteins 29623


#####  print final results
echo
echo "============================================================"
echo "Predictor support and OMArk quality summary"
echo "============================================================"

column -t -s $'\t' "${OUTDIR}/predictor_summary_compact.tsv"

echo
echo "End time: $(date)"