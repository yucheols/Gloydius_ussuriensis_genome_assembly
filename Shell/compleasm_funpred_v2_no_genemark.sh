#!/bin/bash
#SBATCH --job-name=ussuri_no_genemark_compleasm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=50G
#SBATCH --time=72:00:00
#SBATCH --partition=compute
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err


# ===================================================================================
# compleasm assessment of G. ussuriensis proteome output from funannotate predict v2
# this run excluded GeneMark, SNAP, and GlimmerHMM
#
# lineage: sauropsida_odb12
# expected BUSCO orthologs: 6118
# expected protein sequences: 22226
#
# purpose:
#   assess the completeness of the revised structural annotation
#   and compare with the previous GeneMark-inclusive annotation
# ===================================================================================


# activate environment
source ~/.bash_profile
conda activate compleasm

set -euo pipefail


#####  directories and settings

# project directory
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"

# input proteome
INDIR="${PROJECT}/annotation/funannotate_v2_no_genemark/predict_results"
PROT="${INDIR}/Gloydius_ussuriensis_AMNH_21010.proteins.fa"

# output directory
OUTDIR="${PROJECT}/annotation/annotation_qc/funannotate_v2_no_genemark/compleasm"
SPECIES="Gloydius_ussuriensis_funannotate_v2_no_genemark"

OUT="${OUTDIR}/${SPECIES}"
LOG="${OUTDIR}/${SPECIES}.log"

# lineage database
LIBRARY="/home/yshin/mendel-nas1/busco_downloads/lineages"
LINEAGE="sauropsida"
ODB="odb12"

THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "${OUTDIR}"


#####  run Compleasm in protein mode

echo "============================================================"
echo "Running Compleasm in protein mode"
echo "============================================================"

echo "Species: ${SPECIES}"
echo "Input proteome: ${PROT}"
echo "Number of proteins: $(grep -c '^>' "${PROT}")"
echo "Lineage: ${LINEAGE}_${ODB}"
echo "Threads: ${THREADS}"
echo "Start time: $(date)"

compleasm protein \
    -p "${PROT}" \
    -o "${OUT}" \
    -l "${LINEAGE}" \
    --odb "${ODB}" \
    -L "${LIBRARY}" \
    -t "${THREADS}" \
    > "${LOG}" 2>&1


#####  consolidate Compleasm results

SUMMARY="${OUTDIR}/compleasm_proteome_summary.tsv"
RESULT="${OUT}/summary.txt"
NPROT=$(grep -c '^>' "${PROT}")

printf "Species\tProteins\tComplete_pct\tSingle_pct\tDuplicated_pct\tFragmented_pct\tMissing_pct\tComplete_n\tSingle_n\tDuplicated_n\tFragmented_n\tMissing_n\tTotal_BUSCOs\n" > "${SUMMARY}"

awk -v species="${SPECIES}" -v proteins="${NPROT}" '

    {
        gsub(/[[:space:]]/, "", $0)

        if ($0 ~ /^[SDFM]:/) {
            split($0, a, ":")
            split(a[2], b, ",")
            count[a[1]] = b[2] + 0
        }

        if ($0 ~ /^N:/) {
            split($0, a, ":")
            n = a[2] + 0
        }
    }

    END {
        s = count["S"]
        d = count["D"]
        f = count["F"]
        m = count["M"]
        c = s + d

        printf "%s\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%d\t%d\t%d\t%d\t%d\t%d\n",
            species, proteins, 100*c/n, 100*s/n, 100*d/n,
            100*f/n, 100*m/n, c, s, d, f, m, n
    }

' "${RESULT}" >> "${SUMMARY}"


#####  print final results

echo
echo "============================================================"
echo "Compleasm results"
echo "============================================================"

cat "${RESULT}"

echo
column -t -s $'\t' "${SUMMARY}"

echo
echo "Output directory: ${OUT}"
echo "Summary table: ${SUMMARY}"
echo "Compleasm log: ${LOG}"
echo "End time: $(date)"
echo "Compleasm assessment completed"