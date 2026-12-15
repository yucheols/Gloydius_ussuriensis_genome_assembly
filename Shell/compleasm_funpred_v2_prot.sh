#!/bin/bash
#SBATCH --job-name=ussuri_predict_v2_compleasm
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
# 
# lineage: sauropsida_odb12
# expected BUSCO orthologs: 6118
# expected protein sequences: 29623
#
# purpose:
#   assess the completeness of the revised structural
#   genome annotation prior to further annotation refinement
#   and functional annotation
# ===================================================================================

# activate environment
source ~/.bash_profile
conda activate compleasm

set -euo pipefail


#####  directories and settings
# project directory
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"

# input proteome
INDIR="${PROJECT}/annotation/funannotate_v2/predict_results"
PROT="${INDIR}/Gloydius_ussuriensis_AMNH_21010.proteins.fa"

# output directory
OUTDIR="${PROJECT}/annotation/annotation_qc/funannotate_v2/compleasm"
SPECIES="Gloydius_ussuriensis_funannotate_v2"

OUT="${OUTDIR}/${SPECIES}"
LOG="${OUTDIR}/${SPECIES}.log"

# lineage database
LIBRARY="/home/yshin/mendel-nas1/busco_downloads/lineages"

LINEAGE="sauropsida"
ODB="odb12"
EXPECTED_N=6118
EXPECTED_PROTEINS=29623

THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "${OUTDIR}"


#####  sanity check == check input proteome

echo
echo "============================================================"
echo "Checking input proteome"
echo "============================================================"

if [[ ! -s "${PROT}" || ! -r "${PROT}" ]]; then

    echo "ERROR: Empty, broken or unreadable file:"
    echo "${PROT}"

    exit 1

fi

if ! grep -q '^>' "${PROT}"; then

    echo "ERROR: Invalid protein FASTA file:"
    echo "${PROT}"

    exit 1

fi

NPROT=$(grep -c '^>' "${PROT}")

echo "Species: ${SPECIES}"
echo "Input proteome: ${PROT}"
echo "Number of proteins: ${NPROT}"
echo "Expected number of proteins: ${EXPECTED_PROTEINS}"

if [[ "${NPROT}" -ne "${EXPECTED_PROTEINS}" ]]; then

    echo "ERROR: Unexpected number of protein sequences"

    exit 1

fi

echo "Input proteome check passed"


#####  check lineage database

echo
echo "============================================================"
echo "Checking Compleasm lineage database"
echo "============================================================"

if [[ ! -d "${LIBRARY}/${LINEAGE}_${ODB}" ]]; then

    echo "ERROR: Lineage database not found:"
    echo "${LIBRARY}/${LINEAGE}_${ODB}"
    echo
    echo "Check the LIBRARY path before resubmitting."

    exit 1

fi

echo "Lineage: ${LINEAGE}_${ODB}"
echo "Database: ${LIBRARY}/${LINEAGE}_${ODB}"
echo "Expected BUSCO orthologs: ${EXPECTED_N}"
echo "Threads: ${THREADS}"

echo
echo "Compleasm executable:"
command -v compleasm

echo
echo "Installed Compleasm version:"
conda list compleasm


#####  run Compleasm in protein mode

echo
echo "============================================================"
echo "Running Compleasm"
echo "============================================================"

echo "Species: ${SPECIES}"
echo "Start time: $(date)"


# skip previously completed assessment
if [[ -s "${OUT}/summary.txt" && -f "${OUT}/.completed" ]]; then

    echo "Skipping previously completed assessment"
    cat "${OUT}/summary.txt"

else

    # preserve incomplete results from previous attempts
    if [[ -d "${OUT}" ]]; then

        mv "${OUT}" "${OUT}.incomplete.$(date +%Y%m%d_%H%M%S)"

    fi

    # run Compleasm in protein mode
    if compleasm protein \
        -p "${PROT}" \
        -o "${OUT}" \
        -l "${LINEAGE}" \
        --odb "${ODB}" \
        -L "${LIBRARY}" \
        -t "${THREADS}" \
        > "${LOG}" 2>&1; then

        # verify that a summary was generated
        if [[ -s "${OUT}/summary.txt" ]] && \
           grep -Eq "^[[:space:]]*N:[[:space:]]*${EXPECTED_N}[[:space:]]*$" "${OUT}/summary.txt"; then

            echo
            echo "Compleasm results:"
            cat "${OUT}/summary.txt"

        else

            echo "ERROR: Missing or unexpected BUSCO summary"

            exit 1

        fi

    else

        echo "ERROR: Compleasm failed"
        echo "Check log file: ${LOG}"

        exit 1

    fi

fi

echo "End time: $(date)"


#####  consolidate Compleasm results

SUMMARY="${OUTDIR}/compleasm_proteome_summary.tsv"
RESULT="${OUT}/summary.txt"

printf "Species\tProteins\tComplete_pct\tSingle_pct\tDuplicated_pct\tFragmented_pct\tMissing_pct\tComplete_n\tSingle_n\tDuplicated_n\tFragmented_n\tMissing_n\tTotal_BUSCOs\n" > "${SUMMARY}"

awk -v species="${SPECIES}" \
    -v proteins="${NPROT}" \
    -v expected="${EXPECTED_N}" '

    {
        gsub(/[[:space:]]/, "", $0)

        if ($0 ~ /^[SDFM]:/) {
            split($0, a, ":")
            split(a[2], b, ",")
            count[a[1]] = b[2] + 0
            seen[a[1]] = 1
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

        if (seen["S"] && seen["D"] && seen["F"] && seen["M"] &&
            n == expected && s+d+f+m == n) {

            printf "%s\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%d\t%d\t%d\t%d\t%d\t%d\n",
                species,
                proteins,
                100*c/n,
                100*s/n,
                100*d/n,
                100*f/n,
                100*m/n,
                c,s,d,f,m,n

        } else {

            print "ERROR: Invalid BUSCO summary for " species > "/dev/stderr"
            exit 1

        }

    }' "${RESULT}" >> "${SUMMARY}"


# mark assessment as completed after summary validation
touch "${OUT}/.completed"


#####  print final results

echo
echo "============================================================"
echo "Compleasm summary for Gloydius ussuriensis"
echo "============================================================"

column -t -s $'\t' "${SUMMARY}"

echo
echo "Raw Compleasm summary:"
cat "${RESULT}"

echo
echo "Output directory:"
echo "${OUT}"

echo
echo "Summary table:"
echo "${SUMMARY}"

echo
echo "Compleasm log:"
echo "${LOG}"

echo
echo "============================================================"
echo "Compleasm proteome assessment completed successfully"
echo "End time: $(date)"
echo "============================================================"