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


# =========================================================================================
# PSMC parameterization experiment
# haplotype-based variant calling using Dipcall
#
# split haplotype contigs exceeding 200 Mb to avoid BAM CIGAR
# limitations; preserve all nucleotide sequences, translate lowQ
# coordinates, and record artificial split boundaries.
#
# retain the complete chromosome-level reference for alignment.
# restrict downstream callable regions to nonrepetitive autosomes.
#
# all previous dipcall outputs, if they exist, are overwritten without archiving.
# =========================================================================================


# 1. activate conda environment

source /home/yshin/mendel-nas1/miniconda3/etc/profile.d/conda.sh
conda activate dipcall

export LC_ALL=C

set -euo pipefail

# 2. directories and parameters

PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
WORK="${PROJECT}/demography_PSMC_param_test"

REFDIR="${WORK}/00_reference"
HAPDIR="${WORK}/01_haplotypes"
OUT="${WORK}/02_dipcall"

REF="${REFDIR}/reference.full.fa"
AUTOSOMES="${REFDIR}/reference.autosomes.bed"
REPEATS="${REFDIR}/reference.autosomes.repeats.bed"

PREFIX="AMNH_21010"
THREADS=12
MAKE_JOBS=1

# maximum haplotype contig length below the BAM CIGAR limit
MAX_CONTIG_BP=200000000

# exclude 10 kb on either side of artificial split boundaries
# these intervals will later be projected onto reference coordinates
BOUNDARY_MASK_BP=10000

mkdir -p "${OUT}"
cd "${OUT}"


# 3. check input files and software availability

echo "===== CHECK INPUT FILES ====="

for FILE in "${REF}" "${REF}.fai" "${AUTOSOMES}" "${REPEATS}" "${REFDIR}/reference.autosomes.stats.tsv"
do
    test -s "${FILE}"
    ls -lh "${FILE}"
done

for HAP in hap1 hap2
do
    for EXT in fa fa.fai lowQ.merged.bed
    do
        test -s "${HAPDIR}/${PREFIX}.${HAP}.${EXT}"
        ls -lh "${HAPDIR}/${PREFIX}.${HAP}.${EXT}"
    done
done

echo
echo "===== SOFTWARE AVAILABILITY ====="

for TOOL in run-dipcall minimap2 samtools bcftools bedtools bedtk htsbox k8 make python
do
    command -v "${TOOL}"
done


# 4. remove previous Dipcall outputs and record software versions
# original reference and haplotype assemblies remain untouched

echo
echo "===== CLEANING PREVIOUS OUTPUTS ====="

rm -f -- "${PREFIX}".* software_versions.txt normalize_cigar.py prepare_dipcall_haplotypes.py

conda list > software_versions.txt

minimap2 --version
samtools --version
bcftools --version
bedtools --version


# 5. prepare BAM-compatible haplotype assemblies
#
# contigs exceeding the maximum length are divided into approximately
# equal-sized pieces. Shorter contigs retain their original names.
#
# all coordinates are zero-based and half-open.
# original lowQ intervals are translated into the new contig coordinates.
# artificial split boundaries are recorded separately.

cat > prepare_dipcall_haplotypes.py <<'PY'
import sys
from collections import defaultdict

source, fai, lowq, prefix, limit, buffer = sys.argv[1:]
limit, buffer = int(limit), int(buffer)

assert 0 < limit < 2**28 and buffer >= 0

with open(fai) as f:
    lengths = {x.split()[0]: int(x.split()[1]) for x in f}

def read_fasta(path):
    name, seq = None, []
    with open(path, "rb") as f:
        for line in f:
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(seq)
                name, seq = line[1:].split()[0].decode(), []
            else:
                seq.append(line.strip())
        if name is not None:
            yield name, b"".join(seq)

mapping = defaultdict(list)
new_lengths = {}
split_contigs = split_boundaries = boundary_bp = 0
original_lowq = translated_lowq = 0

# Split long contigs and preserve original-to-new coordinate mapping
with open(prefix + ".input.fa", "wb") as fa, \
     open(prefix + ".coordinate_map.tsv", "w") as mp, \
     open(prefix + ".input.split_boundaries.bed", "w") as bd:

    mp.write("Original_contig\tOriginal_start\tOriginal_end\tDipcall_contig\tDipcall_length\tSplit\n")

    for name, seq in read_fasta(source):
        n = len(seq)

        assert name in lengths and n == lengths[name] and n > 0
        assert name not in mapping

        parts = (n + limit - 1) // limit

        if parts > 1:
            split_contigs += 1
            split_boundaries += parts - 1
            print(f"SPLITTING: {name}, {n:,} bp, {parts} pieces")

        for i in range(parts):
            start, end = n*i//parts, n*(i+1)//parts
            new = name if parts == 1 else f"{name}__dipcall_part{i+1:03d}"
            size = end - start

            assert new not in new_lengths and size <= limit
            assert parts == 1 or new not in lengths

            fa.write(b">" + new.encode() + b"\n")

            for j in range(start, end, 100):
                fa.write(seq[j:min(j+100, end)] + b"\n")

            mp.write(f"{name}\t{start}\t{end}\t{new}\t{size}\t{'Yes' if parts > 1 else 'No'}\n")

            mapping[name].append((start, end, new))
            new_lengths[new] = size

            # Mask only artificial boundaries, not natural contig termini
            if i > 0 and buffer > 0:
                b = min(buffer, size)
                bd.write(f"{new}\t0\t{b}\n")
                boundary_bp += b

            if i < parts - 1 and buffer > 0:
                b = max(0, size-buffer)
                bd.write(f"{new}\t{b}\t{size}\n")
                boundary_bp += size-b

# Confirm that all original sequence lengths are preserved
assert set(mapping) == set(lengths)
assert sum(lengths.values()) == sum(new_lengths.values())

# Translate original hifiasm lowQ intervals into Dipcall coordinates
with open(lowq) as src, open(prefix + ".input.lowQ.bed", "w") as dst:
    for line in src:
        if not line.strip() or line.startswith("#"):
            continue

        name, start, end = line.split()[:3]
        start, end = int(start), int(end)

        assert name in mapping and 0 <= start < end <= lengths[name]
        original_lowq += end-start

        for a, b, new in mapping[name]:
            x, y = max(start, a), min(end, b)

            if x < y:
                dst.write(f"{new}\t{x-a}\t{y-a}\n")
                translated_lowq += y-x

assert original_lowq == translated_lowq

# Record haplotype preparation statistics
stats = {
    "Original_contigs": len(lengths),
    "Dipcall_contigs": len(new_lengths),
    "Original_bp": sum(lengths.values()),
    "Dipcall_bp": sum(new_lengths.values()),
    "Largest_original_contig_bp": max(lengths.values()),
    "Largest_Dipcall_contig_bp": max(new_lengths.values()),
    "Split_original_contigs": split_contigs,
    "Artificial_split_boundaries": split_boundaries,
    "Original_lowQ_bp": original_lowq,
    "Translated_lowQ_bp": translated_lowq,
    "Artificial_boundary_mask_bp": boundary_bp
}

with open(prefix + ".input.stats.tsv", "w") as f:
    f.write("Metric\tValue\n")
    for key, value in stats.items():
        f.write(f"{key}\t{value}\n")

print("Sequence length preservation: PASS")
print("LowQ coordinate translation: PASS")
print("Maximum contig length: PASS")
PY


# 6. generate and index modified haplotype FASTAs
# combine translated lowQ intervals and artificial boundary masks

for HAP in hap1 hap2
do
    echo
    echo "===== PREPARING ${HAP} ====="

    P="${PREFIX}.${HAP}"

    python prepare_dipcall_haplotypes.py \
        "${HAPDIR}/${P}.fa" \
        "${HAPDIR}/${P}.fa.fai" \
        "${HAPDIR}/${P}.lowQ.merged.bed" \
        "${P}" "${MAX_CONTIG_BP}" "${BOUNDARY_MASK_BP}"

    samtools faidx "${P}.input.fa"

    ORIGINAL_BP=$(awk '{s+=$2} END {printf "%.0f",s}' "${HAPDIR}/${P}.fa.fai")
    INPUT_BP=$(awk '{s+=$2} END {printf "%.0f",s}' "${P}.input.fa.fai")

    [[ "${ORIGINAL_BP}" == "${INPUT_BP}" ]]

    awk -v limit="${MAX_CONTIG_BP}" '$2 > limit {exit 1}' "${P}.input.fa.fai"

    cat "${P}.input.lowQ.bed" "${P}.input.split_boundaries.bed" | \
        sort -k1,1 -k2,2n | bedtools merge -i - > "${P}.input.exclusion.bed"

    column -t -s $'\t' "${P}.input.stats.tsv"

    echo "Combined exclusion mask:"
    awk '{s+=$3-$2} END {printf "Intervals: %d\nMasked bp: %.0f\n",NR,s}' "${P}.input.exclusion.bed"
done


# 7. generate and execute standard Dipcall Makefile
#
# use the default asm5 alignment preset and retain all chromosomes.
# the -a option permits nonhuman chromosome names.
# sequential Make jobs reduce peak memory consumption.
# remove incomplete targets automatically if a command fails.

echo
echo "===== GENERATING DIPCALL MAKEFILE ====="

run-dipcall -a -t "${THREADS}" "${PREFIX}" "${REF}" \
    "${OUT}/${PREFIX}.hap1.input.fa" \
    "${OUT}/${PREFIX}.hap2.input.fa" > "${PREFIX}.mak"

test -s "${PREFIX}.mak"
cat "${PREFIX}.mak"

echo
echo "===== RUNNING DIPCALL ====="

date

make -j "${MAKE_JOBS}" -f "${PREFIX}.mak" \
    --eval='.DELETE_ON_ERROR:' \
    SHELL=/bin/bash '.SHELLFLAGS=-eu -o pipefail -c'

date


# 8. validate and index alignment and variant files

echo
echo "===== VALIDATING DIPCALL OUTPUTS ====="

for HAP in hap1 hap2
do
    P="${PREFIX}.${HAP}"

    for EXT in paf.gz sam.gz var.gz
    do
        test -s "${P}.${EXT}"
        gzip -t "${P}.${EXT}"
    done

    for TYPE in paf sam
    do
        grep -q 'Real time:' "${P}.${TYPE}.gz.log"
    done

    samtools quickcheck -v "${P}.bam"
    samtools index -@ 8 "${P}.bam"
    samtools flagstat -@ 8 "${P}.bam" > "${P}.flagstat.txt"

    cat "${P}.flagstat.txt"
    echo "PASS: ${HAP}"
done

test -s "${PREFIX}.dip.vcf.gz"
gzip -t "${PREFIX}.dip.vcf.gz"

bcftools index -c -f "${PREFIX}.dip.vcf.gz"

N_VARIANTS=$(bcftools index -n "${PREFIX}.dip.vcf.gz")
[[ "${N_VARIANTS}" -gt 0 ]]

echo "Diploid VCF records: ${N_VARIANTS}"
echo "Dipcall output integrity: PASS"


# 9. generate autosomal confident-region masks
#
# merge overlapping confident intervals and restrict to autosomes.
# subtract Earl Grey repeats from the shared diploid callable regions.
# haplotype lowQ and artificial boundary masks are applied later.

echo
echo "===== PREPARING CONFIDENT REGION MASKS ====="

for TYPE in hap1 hap2 dip
do
    P="${PREFIX}.${TYPE}"

    test -s "${P}.bed"

    sort -k1,1 -k2,2n "${P}.bed" | \
        bedtools merge -i - > "${P}.merged.bed"

    bedtools intersect -sorted -a "${P}.merged.bed" -b "${AUTOSOMES}" | \
        bedtools merge -i - > "${P}.autosomes.bed"

    test -s "${P}.autosomes.bed"
done

bedtools subtract -sorted \
    -a "${PREFIX}.dip.autosomes.bed" \
    -b "${REPEATS}" \
    > "${PREFIX}.dip.autosomes.nonrepeat.bed"

test -s "${PREFIX}.dip.autosomes.nonrepeat.bed"


# 10. calculate genome-wide and per-chromosome callable statistics
#
# report haplotype-specific, shared diploid, and nonrepeat diploid
# coverage. these are preliminary estimates before additional masking.

echo
echo "===== CALLABLE REGION STATISTICS ====="

python - "${PREFIX}" "${AUTOSOMES}" "${REFDIR}/reference.autosomes.stats.tsv" <<'PY'
import sys
from collections import defaultdict

prefix, autosomes, refstats = sys.argv[1:]

def read_bed(path):
    counts = defaultdict(int)
    intervals = 0
    with open(path) as f:
        for line in f:
            chrom, start, end = line.split()[:3]
            counts[chrom] += int(end)-int(start)
            intervals += 1
    return counts, intervals

total, _ = read_bed(autosomes)
total_bp = sum(total.values())

with open(refstats) as f:
    nonrepeat_bp = next(int(x.split()[3]) for x in f if x.startswith("TOTAL\t"))

files = {
    "hap1": prefix + ".hap1.autosomes.bed",
    "hap2": prefix + ".hap2.autosomes.bed",
    "dip": prefix + ".dip.autosomes.bed",
    "dip.nonrepeat": prefix + ".dip.autosomes.nonrepeat.bed"
}

data = {key: read_bed(path) for key, path in files.items()}

# Genome-wide callable sequence statistics
with open(prefix + ".callable_region_summary.tsv", "w") as f:
    f.write("Region\tIntervals\tBases\tAutosomal_percent\tNonrepeat_autosomal_percent\n")

    for key, (counts, intervals) in data.items():
        bp = sum(counts.values())
        pct = f"{100*bp/nonrepeat_bp:.4f}" if key == "dip.nonrepeat" else "NA"
        f.write(f"{key}\t{intervals}\t{bp}\t{100*bp/total_bp:.4f}\t{pct}\n")

# Per-chromosome callable sequence statistics
with open(prefix + ".per_chromosome_callable_stats.tsv", "w") as f:
    f.write("Chromosome\tTotal_bp\tHap1_bp\tHap2_bp\tDiploid_bp\tDiploid_percent\tDiploid_nonrepeat_bp\tDiploid_nonrepeat_percent\n")

    for chrom, bp in list(total.items()) + [("TOTAL", total_bp)]:
        h1, h2, dip, nr = [
            sum(counts.values()) if chrom == "TOTAL" else counts.get(chrom, 0)
            for counts, _ in data.values()
        ]

        assert 0 <= nr <= dip <= min(h1, h2) <= bp
        assert max(h1, h2) <= bp

        f.write(f"{chrom}\t{bp}\t{h1}\t{h2}\t{dip}\t{100*dip/bp:.4f}\t{nr}\t{100*nr/bp:.4f}\n")
PY

column -t -s $'\t' "${PREFIX}.callable_region_summary.tsv"
column -t -s $'\t' "${PREFIX}.per_chromosome_callable_stats.tsv"


# 11. summarize raw variant calls and filter status

echo
echo "===== DIPCALL VCF STATISTICS ====="

bcftools stats "${PREFIX}.dip.vcf.gz" > "${PREFIX}.dip.vcf.stats.txt"
grep '^SN' "${PREFIX}.dip.vcf.stats.txt"

echo
echo "===== VCF FILTER SUMMARY ====="

bcftools query -f '%FILTER\n' "${PREFIX}.dip.vcf.gz" | \
    sort | uniq -c | sort -nr > "${PREFIX}.dip.filter_counts.txt"

cat "${PREFIX}.dip.filter_counts.txt"

echo
echo "===== VCF SAMPLE ====="

bcftools query -l "${PREFIX}.dip.vcf.gz"


# 12. validate final output files

echo
echo "===== FINAL OUTPUT VALIDATION ====="

for HAP in hap1 hap2
do
    for EXT in input.fa input.fa.fai coordinate_map.tsv input.stats.tsv input.exclusion.bed paf.gz bam bam.bai
    do
        test -s "${PREFIX}.${HAP}.${EXT}"
        echo "PASS: ${PREFIX}.${HAP}.${EXT}"
    done

    # individual boundary files may legitimately be empty
    for EXT in input.lowQ.bed input.split_boundaries.bed
    do
        test -f "${PREFIX}.${HAP}.${EXT}"
    done
done

for EXT in dip.bed dip.vcf.gz dip.vcf.gz.csi dip.autosomes.bed dip.autosomes.nonrepeat.bed callable_region_summary.tsv per_chromosome_callable_stats.tsv dip.vcf.stats.txt
do
    test -s "${PREFIX}.${EXT}"
    echo "PASS: ${PREFIX}.${EXT}"
done

echo
echo "===== FINAL OUTPUT FILES ====="

ls -lh "${OUT}"

echo
echo "===== DIPCALL COMPLETE ====="

date