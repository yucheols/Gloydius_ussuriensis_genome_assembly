#!/bin/bash
#SBATCH --job-name=dipcall
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=100G
#SBATCH --time=96:00:00
#SBATCH --partition=compute
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err


# ================================================================
# PSMC diploid consensus calling using dipcall
#
# Input:
#   hifiasm HiFi-only haplotype assemblies
#   complete chromosome-level reference
#
# Output:
#   diploid VCF
#   confident diploid BED
#   haplotype alignments
#   preliminary callable region statistics
# ================================================================


# 1. activate conda environment
source /home/yshin/mendel-nas1/miniconda3/etc/profile.d/conda.sh
conda activate dipcall

set -euo pipefail

# 2. directories and parameters
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
WORK="${PROJECT}/demography_PSMC_param_test"
REFDIR="${WORK}/00_reference"
HAPDIR="${WORK}/01_haplotypes"
OUT="${WORK}/02_dipcall"
REF="${REFDIR}/reference.full.fa"
HAP1="${HAPDIR}/AMNH_21010.hap1.fa"
HAP2="${HAPDIR}/AMNH_21010.hap2.fa"
AUTOSOMES="${REFDIR}/reference.autosomes.bed"
REPEATS="${REFDIR}/reference.autosomes.repeats.bed"
PREFIX="AMNH_21010"

# two concurrent make jobs
# twelve minimap2 threads per alignment
THREADS=12
MAKE_JOBS=2

mkdir -p "${OUT}"
cd "${OUT}"


# 3. check input files
echo
echo "===== CHECK INPUT FILES ====="

for FILE in \
    "${REF}" \
    "${REF}.fai" \
    "${HAP1}" \
    "${HAP1}.fai" \
    "${HAP2}" \
    "${HAP2}.fai" \
    "${AUTOSOMES}" \
    "${REPEATS}"
do
    test -s "${FILE}"
    ls -lh "${FILE}"
done


# 4. check software
echo
echo "===== SOFTWARE AVAILABILITY ====="

for TOOL in \
    run-dipcall \
    minimap2 \
    samtools \
    bcftools \
    bedtools \
    bedtk \
    htsbox \
    k8 \
    make
do
    command -v "${TOOL}"
done


# 5. record software versions
echo
echo "===== SOFTWARE VERSIONS ====="

conda list > software_versions.txt
minimap2 --version
samtools --version
bcftools --version
bedtools --version


# 6. remove previous outputs
# Only files belonging to the specified dipcall prefix are removed

echo
echo "===== CLEANING PREVIOUS OUTPUTS ====="

rm -f -- "${PREFIX}".*


# 7. generate dipcall makefile
echo
echo "===== GENERATING DIPCALL MAKEFILE ====="

run-dipcall \
    -a \
    -t "${THREADS}" \
    "${PREFIX}" \
    "${REF}" \
    "${HAP1}" \
    "${HAP2}" \
    > "${PREFIX}.mak"

test -s "${PREFIX}.mak"

cat "${PREFIX}.mak"


# 8. execute dipcall
echo
echo "===== RUNNING DIPCALL ====="

date

make \
    -j "${MAKE_JOBS}" \
    -f "${PREFIX}.mak" \
    SHELL=/bin/bash \
    '.SHELLFLAGS=-eu -o pipefail -c'

date


# 9. validate dipcall outputs
echo
echo "===== VALIDATING DIPCALL OUTPUTS ====="

for FILE in \
    "${PREFIX}.dip.vcf.gz" \
    "${PREFIX}.dip.bed" \
    "${PREFIX}.hap1.bed" \
    "${PREFIX}.hap2.bed" \
    "${PREFIX}.hap1.paf.gz" \
    "${PREFIX}.hap2.paf.gz" \
    "${PREFIX}.hap1.bam" \
    "${PREFIX}.hap2.bam"
do
    test -s "${FILE}"
    ls -lh "${FILE}"
done

gzip -t "${PREFIX}.dip.vcf.gz"
gzip -t "${PREFIX}.hap1.paf.gz"
gzip -t "${PREFIX}.hap2.paf.gz"

samtools quickcheck -v \
    "${PREFIX}.hap1.bam" \
    "${PREFIX}.hap2.bam"

echo "Dipcall output integrity: PASS"


# 10. index VCF and BAM files
echo
echo "===== INDEXING OUTPUT FILES ====="

bcftools index -f "${PREFIX}.dip.vcf.gz"
samtools index -@ 8 "${PREFIX}.hap1.bam"
samtools index -@ 8 "${PREFIX}.hap2.bam"


# 11. sort and merge confident regions
echo
echo "===== PREPARING CONFIDENT REGION MASKS ====="

for TYPE in hap1 hap2 dip
do
    LC_ALL=C sort -k1,1 -k2,2n "${PREFIX}.${TYPE}.bed" | \
        bedtools merge -i - \
        > "${PREFIX}.${TYPE}.merged.bed"

    bedtools intersect -sorted \
        -a "${PREFIX}.${TYPE}.merged.bed" \
        -b "${AUTOSOMES}" | \
        bedtools merge -i - \
        > "${PREFIX}.${TYPE}.autosomes.bed"

    test -s "${PREFIX}.${TYPE}.autosomes.bed"
done


# 12. exclude autosomal repeats
# preliminary mask before incorporating haplotype lowQ regions
echo
echo "===== EXCLUDING AUTOSOMAL REPEATS ====="

bedtools subtract -sorted \
    -a "${PREFIX}.dip.autosomes.bed" \
    -b "${REPEATS}" \
    > "${PREFIX}.dip.autosomes.nonrepeat.bed"

test -s "${PREFIX}.dip.autosomes.nonrepeat.bed"


# 13. summarize confident autosomal regions
echo
echo "===== AUTOSOMAL CALLABLE REGION SUMMARY ====="

TOTAL_AUTO=$(
    awk '{bp += $3 - $2} END {printf "%.0f", bp}' \
        "${AUTOSOMES}"
)

TOTAL_NONREPEAT=$(
    awk -F '\t' '$1 == "TOTAL" {print $4}' \
        "${REFDIR}/reference.autosomes.stats.tsv"
)

SUMMARY="${PREFIX}.callable_region_summary.tsv"

printf "Region\tIntervals\tBases\tAutosomal_percent\tNonrepeat_autosomal_percent\n" \
    > "${SUMMARY}"

for TYPE in hap1 hap2 dip dip.nonrepeat
do

    if [[ "${TYPE}" == "dip.nonrepeat" ]]
    then
        BED="${PREFIX}.dip.autosomes.nonrepeat.bed"
    else
        BED="${PREFIX}.${TYPE}.autosomes.bed"
    fi

    awk \
        -v region="${TYPE}" \
        -v total="${TOTAL_AUTO}" \
        -v nonrepeat="${TOTAL_NONREPEAT}" '
        {
            bp += $3 - $2
        }
        END {
            if (region == "dip.nonrepeat") {
                printf "%s\t%d\t%.0f\t%.4f\t%.4f\n",
                    region, NR, bp,
                    100 * bp / total,
                    100 * bp / nonrepeat
            } else {
                printf "%s\t%d\t%.0f\t%.4f\tNA\n",
                    region, NR, bp,
                    100 * bp / total
            }
        }
    ' "${BED}" >> "${SUMMARY}"

done

column -t -s $'\t' "${SUMMARY}"


# 14. calculate per-chromosome callable coverage
echo
echo "===== PER-CHROMOSOME CALLABLE COVERAGE ====="

awk -v OFS='\t' '
    BEGIN {
        print "Chromosome", \
              "Total_bp", \
              "Hap1_bp", \
              "Hap2_bp", \
              "Diploid_bp", \
              "Diploid_percent", \
              "Diploid_nonrepeat_bp", \
              "Diploid_nonrepeat_percent"
    }

    FILENAME == ARGV[1] {
        h1[$1] += $3 - $2
        next
    }

    FILENAME == ARGV[2] {
        h2[$1] += $3 - $2
        next
    }

    FILENAME == ARGV[3] {
        dip[$1] += $3 - $2
        next
    }

    FILENAME == ARGV[4] {
        nonrepeat[$1] += $3 - $2
        next
    }

    {
        chr = $1
        total = $3 - $2

        printf "%s\t%.0f\t%.0f\t%.0f\t%.0f\t%.4f\t%.0f\t%.4f\n",
            chr,
            total,
            h1[chr],
            h2[chr],
            dip[chr],
            100 * dip[chr] / total,
            nonrepeat[chr],
            100 * nonrepeat[chr] / total

        sum_total += total
        sum_h1 += h1[chr]
        sum_h2 += h2[chr]
        sum_dip += dip[chr]
        sum_nonrepeat += nonrepeat[chr]
    }

    END {
        printf "TOTAL\t%.0f\t%.0f\t%.0f\t%.0f\t%.4f\t%.0f\t%.4f\n",
            sum_total,
            sum_h1,
            sum_h2,
            sum_dip,
            100 * sum_dip / sum_total,
            sum_nonrepeat,
            100 * sum_nonrepeat / sum_total
    }
' \
    "${PREFIX}.hap1.autosomes.bed" \
    "${PREFIX}.hap2.autosomes.bed" \
    "${PREFIX}.dip.autosomes.bed" \
    "${PREFIX}.dip.autosomes.nonrepeat.bed" \
    "${AUTOSOMES}" \
    > "${PREFIX}.per_chromosome_callable_stats.tsv"

column -t -s $'\t' \
    "${PREFIX}.per_chromosome_callable_stats.tsv"


# 15. calculate raw VCF statistics
echo
echo "===== DIPCALL VCF STATISTICS ====="

bcftools stats "${PREFIX}.dip.vcf.gz" \
    > "${PREFIX}.dip.vcf.stats.txt"

grep '^SN' "${PREFIX}.dip.vcf.stats.txt"


# 16. summarize VCF filter status
echo
echo "===== VCF FILTER SUMMARY ====="

bcftools query \
    -f '%FILTER\n' \
    "${PREFIX}.dip.vcf.gz" | \
    LC_ALL=C sort | \
    uniq -c | \
    sort -nr \
    > "${PREFIX}.dip.filter_counts.txt"

cat "${PREFIX}.dip.filter_counts.txt"


# 17. inspect VCF sample name
echo
echo "===== VCF SAMPLE ====="

bcftools query -l "${PREFIX}.dip.vcf.gz"


# 18. inspect final output files
echo
echo "===== FINAL OUTPUT FILES ====="

ls -lh "${OUT}"

echo
echo "===== DIPCALL COMPLETE ====="

date