#!/bin/bash
#SBATCH --job-name=psmc_hapbased_consensus
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --partition=compute
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err


# ================================================================
# PSMC parameterization experiment
# haplotype-derived diploid consensus and PSMCFA
#
# Input:
#   dipcall diploid VCF and confident nonrepeat autosomal BED
#   haplotype PAF alignments and translated exclusion masks
#
# Workflow:
#   1. project haplotype exclusion masks onto reference coordinates
#   2. mask alignment gaps, indels and unreliable variants
#   3. construct reference-length diploid consensus
#   4. generate PSMCFA and quantify retained information
#
# ================================================================


# 1. activate conda environments and check PSMC availability
source /home/yshin/mendel-nas1/miniconda3/etc/profile.d/conda.sh
PSMC_ENV="psmc"

conda activate "${PSMC_ENV}"
command -v fq2psmcfa

conda activate dipcall

export LC_ALL=C

set -euo pipefail

# 2. directories and parameters
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
WORK="${PROJECT}/demography_PSMC_param_test"

REFDIR="${WORK}/00_reference"
DIP="${WORK}/02_dipcall"
OUT="${WORK}/03_consensus"

PREFIX="AMNH_21010"
FINAL="${PREFIX}.haplotypes.autosomes"

REF="${REFDIR}/reference.full.fa"
AUTOSOMES="${REFDIR}/reference.autosomes.bed"
VCF="${DIP}/${PREFIX}.dip.vcf.gz"
CALLABLE="${DIP}/${PREFIX}.dip.autosomes.nonrepeat.bed"

BIN_SIZE=100

mkdir -p "${OUT}"
cd "${OUT}"


# 3. check input files and software
echo "===== CHECK INPUT FILES ====="

for FILE in "${REF}" "${REF}.fai" "${AUTOSOMES}" "${VCF}" "${VCF}.csi" "${CALLABLE}"
do
    test -s "${FILE}"
    ls -lh "${FILE}"
done

for HAP in hap1 hap2
do
    for EXT in paf.gz input.fa input.fa.fai input.exclusion.bed
    do
        test -s "${DIP}/${PREFIX}.${HAP}.${EXT}"
    done
done

for TOOL in python samtools bcftools bedtools
do
    command -v "${TOOL}"
done

[[ "$(bcftools query -l "${VCF}" | wc -l)" -eq 1 ]]

# overwrite previous consensus outputs without archiving (if they exist)
rm -f -- "${PREFIX}".* project_haplotype_masks.py build_consensus.py


# 4. project haplotype exclusion masks onto reference coordinates
#
# use the cg:Z CIGAR tag from minimap2 PAF alignments.
# follow dipcall's qualifying alignment criteria:
# alignment length >= 50 kb and mapping quality >= 5.
#
# correctly handle forward and reverse-strand alignments.
# also mask ambiguous haplotype bases and reference alignment gaps.
# all BED coordinates are zero-based and half-open.

cat > project_haplotype_masks.py <<'PY'
import sys
import gzip
import re
from collections import defaultdict

paf, bed, fasta, autosomes, prefix = sys.argv[1:]

auto = {x.split()[0]: int(x.split()[2]) for x in open(autosomes)}
masks = defaultdict(list)

# Read translated lowQ and artificial split-boundary intervals
for line in open(bed):
    chrom, start, end = line.split()[:3]
    masks[chrom].append((int(start), int(end)))

# Include ambiguous nucleotide positions in the haplotype assemblies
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

for chrom, seq in read_fasta(fasta):
    for m in re.finditer(rb"[^ACGTacgt]+", seq):
        masks[chrom].append(m.span())

# Merge overlapping query-coordinate exclusion intervals
for chrom, intervals in masks.items():
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(end, merged[-1][1])
        else:
            merged.append([start, end])
    masks[chrom] = merged

cigar_pattern = re.compile(r"(\d+)([M=XIDN])")

alignments = 0
projected_bp = 0
gap_bp = 0

with gzip.open(paf, "rt") as src, \
     open(prefix + ".projected_mask.raw.bed", "w") as out, \
     open(prefix + ".alignment_gaps.raw.bed", "w") as gaps:

    for line in src:
        f = line.rstrip().split("\t")

        if len(f) < 12 or f[5] not in auto:
            continue

        if int(f[10]) < 50000 or int(f[11]) < 5:
            continue

        tags = {x[:2]: x[5:] for x in f[12:]}

        # Match paftools filtering of secondary alignments
        if tags.get("tp") in ("S", "i") or ("s1" in tags and "s2" not in tags):
            continue

        name, qlen, qs, qe = f[0], int(f[1]), int(f[2]), int(f[3])
        strand, chrom = f[4], f[5]
        rs, re_ = int(f[7]), int(f[8])

        assert int(f[6]) == auto[chrom]
        assert 0 <= qs < qe <= qlen
        assert 0 <= rs < re_ <= auto[chrom]

        cg = tags["cg"]
        intervals = masks.get(name, [])

        # Convert reverse-strand query coordinates to alignment orientation
        if strand == "-":
            intervals = sorted((qlen-b, qlen-a) for a, b in intervals)
            qs, qe = qlen-qe, qlen-qs

        q, r, i = qs, rs, 0
        parsed = 0
        alignments += 1

        for m in cigar_pattern.finditer(cg):
            assert m.start() == parsed
            parsed = m.end()

            n, op = int(m.group(1)), m.group(2)

            # Match/substitution blocks consume query and reference bases
            if op in ("M", "=", "X"):

                while i < len(intervals) and intervals[i][1] <= q:
                    i += 1

                j = i

                while j < len(intervals) and intervals[j][0] < q+n:
                    a, b = intervals[j]
                    x, y = max(a, q), min(b, q+n)

                    if x < y:
                        start, end = r+x-q, r+y-q
                        out.write(f"{chrom}\t{start}\t{end}\n")
                        projected_bp += end-start

                    j += 1

                q += n
                r += n

            # Insertions consume query bases only.
            # Mask the adjacent reference bases conservatively.
            elif op == "I":
                a, b = max(0, r-1), min(auto[chrom], r+1)
                gaps.write(f"{chrom}\t{a}\t{b}\n")
                gap_bp += b-a
                q += n

            # Deletions/skips consume reference bases only
            elif op in ("D", "N"):
                gaps.write(f"{chrom}\t{r}\t{r+n}\n")
                gap_bp += n
                r += n

        # Verify that CIGAR operations reproduce PAF coordinates
        assert parsed == len(cg)
        assert q == qe and r == re_

assert alignments > 0

print(f"Qualifying alignments: {alignments:,}")
print(f"Projected exclusion bases before merging: {projected_bp:,}")
print(f"Alignment gap bases before merging: {gap_bp:,}")
PY


echo
echo "===== PROJECTING HAPLOTYPE EXCLUSION MASKS ====="

for HAP in hap1 hap2
do
    P="${PREFIX}.${HAP}"

    echo
    echo "----- ${HAP} -----"

    python project_haplotype_masks.py \
        "${DIP}/${P}.paf.gz" \
        "${DIP}/${P}.input.exclusion.bed" \
        "${DIP}/${P}.input.fa" \
        "${AUTOSOMES}" "${P}"

    for TYPE in projected_mask alignment_gaps
    do
        sort -k1,1 -k2,2n "${P}.${TYPE}.raw.bed" | \
            bedtools merge -i - > "${P}.${TYPE}.bed"

        rm -f "${P}.${TYPE}.raw.bed"
    done
done


# 5. combine reference-coordinate exclusion masks
#
# start from the existing Dipcall nonrepeat autosomal regions.
# remove projected haplotype exclusions and alignment gaps.

echo
echo "===== COMBINING EXCLUSION MASKS ====="

cat "${PREFIX}".hap{1,2}.projected_mask.bed | \
    sort -k1,1 -k2,2n | bedtools merge -i - \
    > "${PREFIX}.projected_haplotype_mask.bed"

cat "${PREFIX}".hap{1,2}.alignment_gaps.bed | \
    sort -k1,1 -k2,2n | bedtools merge -i - \
    > "${PREFIX}.alignment_gaps.bed"

cat "${PREFIX}.projected_haplotype_mask.bed" \
    "${PREFIX}.alignment_gaps.bed" | \
    sort -k1,1 -k2,2n | bedtools merge -i - \
    > "${PREFIX}.additional_exclusion.bed"

bedtools subtract -sorted \
    -a "${CALLABLE}" \
    -b "${PREFIX}.additional_exclusion.bed" \
    > "${PREFIX}.preconsensus_callable.bed"

test -s "${PREFIX}.preconsensus_callable.bed"


# 6. construct diploid consensus from the Dipcall VCF
#
# initialize all reference positions as N.
# restore reference bases only inside confident callable intervals.
#
# apply unfiltered/PASS biallelic SNP genotypes:
#   homozygous -> A/C/G/T
#   heterozygous -> two-base IUPAC code
#
# mask filtered calls, missing genotypes, indels, complex variants
# and multiallelic sites. Apply these masks after SNP editing.
#
# preserve original reference chromosome lengths throughout.

cat > build_consensus.py <<'PY'
import sys
import re
import gzip
import subprocess
from collections import defaultdict

ref, vcf, autosomes, callable_bed, prefix = sys.argv[1:]

auto = {x.split()[0]: int(x.split()[2]) for x in open(autosomes)}
regions = defaultdict(list)

for line in open(callable_bed):
    chrom, start, end = line.split()[:3]
    regions[chrom].append((int(start), int(end)))

iupac = {
    "AC": "M", "AG": "R", "AT": "W",
    "CG": "S", "CT": "Y", "GT": "K"
}

# Convert any ambiguous reference nucleotide to N
translation = bytes(i if i in b"ACGT" else ord("N") for i in range(256))

with gzip.open(prefix + ".diploid.fa.gz", "wb", compresslevel=3) as fasta, \
     open(prefix + ".callable.bed", "w") as bed, \
     open(prefix + ".variant_mask.raw.bed", "w") as mask, \
     open(prefix + ".consensus_stats.tsv", "w") as stats:

    header = "Chromosome\tTotal_bp\tCallable_bp\tMasked_bp\tHet_SNPs\tCallable_percent\tHeterozygosity"
    stats.write(header + "\n")

    totals = [0, 0, 0, 0]

    for chrom, length in auto.items():

        print(f"Processing {chrom}: {length:,} bp", flush=True)

        raw = subprocess.check_output(["samtools", "faidx", ref, chrom])
        reference = b"".join(raw.splitlines()[1:]).upper()

        assert len(reference) == length

        # Start with a completely masked chromosome
        seq = bytearray(b"N") * length

        # Restore callable, unambiguous reference bases
        for start, end in regions[chrom]:
            assert 0 <= start < end <= length
            seq[start:end] = reference[start:end].translate(translation)

        # Process VCF genotypes in reference coordinate space
        command = [
            "bcftools", "query", "-r", chrom,
            "-f", "%POS\t%REF\t%ALT\t%FILTER[\t%GT]\t%END\n", vcf
        ]

        exclusions = []
        previous = -1

        with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as proc:

            for line in proc.stdout:
                pos, r, alt, filt, gt, end = line.rstrip().split("\t")

                start = int(pos)-1
                r, alt = r.upper(), alt.upper()
                stop = max(start+len(r), int(end))

                assert 0 <= start < stop <= length
                assert start >= previous

                # Verify VCF REF against the reference assembly
                assert reference[start:start+len(r)] == r.encode(), (chrom, pos, r)

                valid = (
                    filt in (".", "PASS")
                    and len(r) == 1 and r in "ACGT"
                    and len(alt) == 1 and alt in "ACGT"
                    and gt in ("0|0", "0|1", "1|0", "1|1",
                               "0/0", "0/1", "1/0", "1/1")
                    and start != previous
                )

                previous = start

                if not valid:
                    exclusions.append((start, stop))
                    mask.write(f"{chrom}\t{start}\t{stop}\n")
                    continue

                # Never restore a previously masked position
                if seq[start] == ord("N"):
                    continue

                alleles = [r, alt]
                a, b = [alleles[int(x)] for x in re.split(r"[/|]", gt)]

                code = a if a == b else iupac["".join(sorted((a, b)))]
                seq[start] = ord(code)

            assert proc.wait() == 0

        # Mask unreliable variant positions after all SNP edits
        for start, end in exclusions:
            seq[start:end] = b"N" * (end-start)

        # Count actual callable and heterozygous consensus bases
        masked = seq.count(b"N")
        callable_bp = length-masked
        het = sum(seq.count(bytes([x])) for x in b"MRWSYK")

        assert 0 < callable_bp <= length
        assert het <= callable_bp

        # Save final callable regions directly from consensus sequence
        for m in re.finditer(rb"[ACGTRYSWKM]+", seq):
            bed.write(f"{chrom}\t{m.start()}\t{m.end()}\n")

        # Write reference-length diploid FASTA
        fasta.write(b">" + chrom.encode() + b"\n")

        for i in range(0, length, 80):
            fasta.write(seq[i:i+80] + b"\n")

        values = [length, callable_bp, masked, het]
        totals = [a+b for a, b in zip(totals, values)]

        stats.write(
            f"{chrom}\t{length}\t{callable_bp}\t{masked}\t{het}\t"
            f"{100*callable_bp/length:.6f}\t{het/callable_bp:.8f}\n"
        )

    length, callable_bp, masked, het = totals

    stats.write(
        f"TOTAL\t{length}\t{callable_bp}\t{masked}\t{het}\t"
        f"{100*callable_bp/length:.6f}\t{het/callable_bp:.8f}\n"
    )
PY


echo
echo "===== CONSTRUCTING DIPLOID CONSENSUS ====="

python build_consensus.py \
    "${REF}" "${VCF}" "${AUTOSOMES}" \
    "${PREFIX}.preconsensus_callable.bed" "${FINAL}"

gzip -t "${FINAL}.diploid.fa.gz"

sort -k1,1 -k2,2n "${FINAL}.variant_mask.raw.bed" | \
    bedtools merge -i - > "${FINAL}.variant_mask.bed"

rm -f "${FINAL}.variant_mask.raw.bed"


# 7. summarize information retained after each masking stage

echo
echo "===== MASKING AND INFORMATION RETENTION ====="

SUMMARY="${PREFIX}.masking_summary.tsv"

printf "Stage\tRetained_bp\n" > "${SUMMARY}"

for FILE in \
    "${AUTOSOMES}" \
    "${DIP}/${PREFIX}.dip.autosomes.bed" \
    "${CALLABLE}" \
    "${PREFIX}.preconsensus_callable.bed" \
    "${FINAL}.callable.bed"
do
    awk -v stage="$(basename "${FILE}")" \
        '{bp+=$3-$2} END {printf "%s\t%.0f\n",stage,bp}' \
        "${FILE}" >> "${SUMMARY}"
done

column -t -s $'\t' "${SUMMARY}"

echo
echo "===== DIPLOID CONSENSUS STATISTICS ====="

column -t -s $'\t' "${FINAL}.consensus_stats.tsv"

# validate that the final callable BED and consensus statistics agree
BED_BP=$(awk '{s+=$3-$2} END {printf "%.0f",s}' "${FINAL}.callable.bed")
CONSENSUS_BP=$(awk -F '\t' '$1=="TOTAL" {print $3}' "${FINAL}.consensus_stats.tsv")

[[ "${BED_BP}" == "${CONSENSUS_BP}" ]]

echo "Final callable BED and consensus concordance: PASS"


# 8. generate PSMCFA using standard PSMC preprocessing
#
# use 100-bp bins and the standard fq2psmcfa missing-data rules.
# no FASTA splitting or bootstrap resampling.

conda activate "${PSMC_ENV}"

echo
echo "===== GENERATING PSMCFA ====="

fq2psmcfa -s "${BIN_SIZE}" \
    "${FINAL}.diploid.fa.gz" \
    > "${FINAL}.psmcfa"

test -s "${FINAL}.psmcfa"


# 9. quantify PSMCFA information content
#
# T = callable bin without a heterozygous site
# K = callable bin containing at least one heterozygous site
# N = missing bin
#
# explicitly report chromosomes omitted by fq2psmcfa.

echo
echo "===== PSMCFA STATISTICS ====="

awk '
    BEGIN {
        OFS="\t"
        print "Chromosome","Total_bins","T","K","N","Callable_bins","Callable_percent","K_among_callable_percent"
    }

    function report() {
        if (name=="") return
        total=t+k+n
        callable=t+k
        printf "%s\t%d\t%d\t%d\t%d\t%d\t%.6f\t%.6f\n",
            name,total,t,k,n,callable,
            100*callable/total,(callable ? 100*k/callable : 0)
        st+=t; sk+=k; sn+=n
    }

    /^>/ {
        report()
        name=substr($1,2)
        t=k=n=0
        next
    }

    {
        if ($0 ~ /[^TKN]/) {
            print "ERROR: Invalid PSMCFA characters" > "/dev/stderr"
            exit 1
        }

        s=$0; t+=gsub(/T/,"",s)
        s=$0; k+=gsub(/K/,"",s)
        s=$0; n+=gsub(/N/,"",s)
    }

    END {
        report()
        total=st+sk+sn
        callable=st+sk

        if (total==0 || sk==0) exit 1

        printf "TOTAL\t%d\t%d\t%d\t%d\t%d\t%.6f\t%.6f\n",
            total,st,sk,sn,callable,
            100*callable/total,100*sk/callable
    }
' "${FINAL}.psmcfa" > "${FINAL}.psmcfa_stats.tsv"

column -t -s $'\t' "${FINAL}.psmcfa_stats.tsv"


# 10. validate chromosome retention and bin counts

echo
echo "===== PSMCFA CHROMOSOME RETENTION ====="

awk -F '\t' '
    BEGIN {
        OFS="\t"
        print "Chromosome","Consensus_bp","Callable_bp","Callable_percent","Expected_bins","Actual_bins","Status"
    }

    NR==FNR {
        if ($1!="Chromosome" && $1!="TOTAL") bins[$1]=$2
        next
    }

    $1!="Chromosome" && $1!="TOTAL" {
        expected=int(($2+99)/100)
        actual=bins[$1]+0
        status=(actual>0 ? "Retained" : "Excluded")

        if (actual>0 && actual!=expected) failed=1

        print $1,$2,$3,$6,expected,actual,status
    }

    END {
        if (failed) exit 1
    }
' "${FINAL}.psmcfa_stats.tsv" \
  "${FINAL}.consensus_stats.tsv" \
  > "${FINAL}.chromosome_retention.tsv"

column -t -s $'\t' "${FINAL}.chromosome_retention.tsv"

echo
echo "===== INFORMATION IN RETAINED PSMCFA CHROMOSOMES ====="

awk -F '\t' '
    NR==FNR {
        if ($7=="Retained") keep[$1]=1
        next
    }

    $1 in keep {
        chr++
        total+=$2
        callable+=$3
        het+=$5
    }

    END {
        if (chr==0 || callable==0) exit 1

        printf "Retained chromosomes: %d\n",chr
        printf "Total chromosome bp: %.0f\n",total
        printf "Callable bp: %.0f\n",callable
        printf "Heterozygous SNPs: %.0f\n",het
        printf "Heterozygosity: %.8f\n",het/callable
    }
' "${FINAL}.chromosome_retention.tsv" \
  "${FINAL}.consensus_stats.tsv" | \
  tee "${FINAL}.psmc_input_summary.txt"


# 11. validate final output files and record input checksum
#
# all three PSMC models must use this exact PSMCFA file.

echo
echo "===== FINAL OUTPUT VALIDATION ====="

for EXT in diploid.fa.gz callable.bed consensus_stats.tsv psmcfa psmcfa_stats.tsv chromosome_retention.tsv psmc_input_summary.txt
do
    test -s "${FINAL}.${EXT}"
    echo "PASS: ${FINAL}.${EXT}"
done

sha256sum "${FINAL}.psmcfa" > "${FINAL}.psmcfa.sha256"

cat "${FINAL}.psmcfa.sha256"

echo
echo "===== FINAL OUTPUT FILES ====="

ls -lh "${OUT}"

echo
echo "===== DIPLOID CONSENSUS AND PSMCFA COMPLETE ====="

date