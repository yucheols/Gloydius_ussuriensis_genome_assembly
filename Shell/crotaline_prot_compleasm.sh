#!/bin/bash
#SBATCH --job-name=compleasm_proteomes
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


# ============================================================
# compleasm wrapper for crotaline proteomes
#
# mode: protein
# lineage: sauropsida_odb12
# expected BUSCO orthologs: 6118
#
# purpose:
#   assess the completeness of additional snake proteomes
#   prior to their inclusion as protein evidence in
#   funannotate predict
# ============================================================


# activate environment
source ~/.bash_profile
conda activate compleasm

set -euo pipefail

#####  directories and settings
# project directory
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"

# input proteomes
INDIR="${PROJECT}/annotation/proteomes/additional_prot"

# output directory
OUTDIR="${PROJECT}/annotation/proteomes/compleasm"

# lineage database
LIBRARY="/home/yshin/mendel-nas1/busco_downloads/lineages"

LINEAGE="sauropsida"
ODB="odb12"
EXPECTED_N=6118

THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "${OUTDIR}"
mkdir -p "${OUTDIR}/logs"

# identify input proteomes
shopt -s nullglob
PROTEOMES=("${INDIR}"/*.protein.faa)


#####  sanity check == check input files
echo
echo "============================================================"
echo "Checking input proteomes"
echo "============================================================"

if [[ ${#PROTEOMES[@]} -eq 0 ]]; then
    echo "ERROR: No protein FASTA files found"
    exit 1
fi

echo "Number of proteomes: ${#PROTEOMES[@]}"
echo

for PROT in "${PROTEOMES[@]}"; do

    if [[ ! -s "${PROT}" || ! -r "${PROT}" ]]; then
        echo "ERROR: Empty, broken or unreadable file: ${PROT}"
        exit 1
    fi

    if ! grep -q '^>' "${PROT}"; then
        echo "ERROR: Invalid FASTA file: ${PROT}"
        exit 1
    fi

    NAME=$(basename "${PROT}")
    N=$(grep -c '^>' "${PROT}")

    printf "%-45s %s proteins\n" "${NAME}" "${N}"

done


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
echo "Threads: ${THREADS}"


#####  run Compleasm for each proteome

FAILED="${OUTDIR}/failed_proteomes.txt"

: > "${FAILED}"

for PROT in "${PROTEOMES[@]}"; do

    SPECIES=$(basename "${PROT}" .protein.faa)

    OUT="${OUTDIR}/${SPECIES}"
    LOG="${OUTDIR}/logs/${SPECIES}.log"

    echo
    echo "============================================================"
    echo "Species: ${SPECIES}"
    echo "Start time: $(date)"
    echo "============================================================"

    # skip previously completed assessments
    if [[ -s "${OUT}/summary.txt" && -f "${OUT}/.completed" ]]; then

        echo "Skipping previously completed assessment"
        cat "${OUT}/summary.txt"

        continue

    fi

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

            touch "${OUT}/.completed"

            echo
            echo "Compleasm results:"
            cat "${OUT}/summary.txt"

        else

            echo "ERROR: Missing or unexpected BUSCO summary"
            echo "${SPECIES}" >> "${FAILED}"

        fi

    else

        echo "ERROR: Compleasm failed for ${SPECIES}"
        echo "${SPECIES}" >> "${FAILED}"

    fi

    echo "End time: $(date)"

done


#####  consolidate compleasm results
SUMMARY="${OUTDIR}/compleasm_proteome_summary.tsv"

printf "Species\tProteins\tComplete_pct\tSingle_pct\tDuplicated_pct\tFragmented_pct\tMissing_pct\tComplete_n\tSingle_n\tDuplicated_n\tFragmented_n\tMissing_n\tTotal_BUSCOs\n" > "${SUMMARY}"

for PROT in "${PROTEOMES[@]}"; do

    SPECIES=$(basename "${PROT}" .protein.faa)

    RESULT="${OUTDIR}/${SPECIES}/summary.txt"

    if [[ ! -s "${RESULT}" || ! -f "${OUTDIR}/${SPECIES}/.completed" ]]; then
        continue
    fi

    NPROT=$(grep -c '^>' "${PROT}")

    awk -v species="${SPECIES}" \
        -v proteins="${NPROT}" \
        -v expected="${EXPECTED_N}" '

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

        if (n == expected && s+d+f+m == n) {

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

done


#####  rank proteomes by complete BUSCO percentage

RANKED="${OUTDIR}/compleasm_proteome_summary_ranked.tsv"

{
    head -n 1 "${SUMMARY}"
    tail -n +2 "${SUMMARY}" | sort -t $'\t' -k3,3nr
} > "${RANKED}"


#####  print final results

echo
echo "============================================================"
echo "compleasm summary for all proteomes"
echo "============================================================"

column -t -s $'\t' "${RANKED}"

echo
echo "Summary table:"
echo "${SUMMARY}"

echo
echo "Ranked summary table:"
echo "${RANKED}"

echo
echo "Failed assessments:"

if [[ -s "${FAILED}" ]]; then

    cat "${FAILED}"
    echo "WARNING: Some assessments failed."
    exit 1

else

    echo "None"

fi

echo
echo "============================================================"
echo "compleasm proteome assessment completed"
echo "End time: $(date)"
echo "============================================================"