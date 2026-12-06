## PSMC parameter sensitivity test
Our PSMC run produced a sharp peak indicative of population increase towards the present, and some bootstrap replicates show sharp decreases in Ne immediately following this peak. A paper by Hilgers et al. (2025) demostrated that apparently false PSMC curves (sharp peak in Ne in the second time interval immediately followed by population crash in the first [i.e., most recent] time interval of estimation) can occur when default parameters are used. We also used this paramter and we should realize that this was optimized for humans. 

The time window specification for this default parameter is: 4x1 + 25x2 + 4x1 + 6x1. What this means is, the first four time intervals are grouped into one big interval (hence 4x1), the next 25 intervals are grouped into sets of 2 intervals (hence 25x2), etc. The problem here (as I understand it) is that when Ne is estimated for this large first interval, and when population decline occurs in this interval, PSMC will overcompensate for this by inferring exaggerated Ne peak in the immediately preceding time interval. Obviously, bootstrapping is insufficient to overcome this potential technical artifact because it only serves to test the runs *within* a set parameterization. The only way to directly test for this is modifying this time interval specification.

Here, we will test whether the use of this parameter produced the apparent peak we saw in our primary run. Following the style of Hilgers et al., we will test two different modifications of this time interval parameter:
  1) Dividing the first time interval into 2: `-p 2 + 2 + 25 × 2 + 4 + 6`
  2) Dividing the first time interval into 4: `-p 1 + 1 + 1 + 1 + 25 × 2 + 4 + 6`

We will run this with 500 iterations and examine the primary fit to see if the Ne peak we initially estimated was indeed an artifact.

### Directory structure
Let's setup a suitable directory structure:
```sh
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
WORK="${PROJECT}/demography_PSMC_param_test"

mkdir -p "${WORK}"/{00_reference,01_haplotypes,02_dipcall,03_consensus,04_psmc,05_model_comparison}

cd "${WORK}"
```

### Diploid consensus sequence using `hifiasm` output
Another thing we are going to do differently here is how we generate the diploid consensus sequence used for PSMC. Rather than mapping the low-coverage Illumina read back to the haploid reference (which we did initially and how it was done in the original PSMC paper by Li and Durbin), we will use the two haplotypes output by `hifiasm` to generate the necessary diploid information. Specifically, we will use `dipcall` to identify variants from two haplotype assemblies aligned to a common reference.

### Step 1: Prepare input files
Our original hifiasm outputs are store in: `/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/PacBio_Revio/hifiasm`, and the relevant filenames are:
```sh
Gloydius_ussuriensis_v1.asm.bp.hap1.p_ctg.gfa
Gloydius_ussuriensis_v1.asm.bp.hap2.p_ctg.gfa
```

Now, we will do the following with the script below:
  1) Convert the two GFA files into FASTA files.
  2) Copy the corresponding low-quality BED files.
  3) Index both FASTA files.
  4) Calculate assembly statistics.
  5) Assess the extent of low-quality regions.

```sh
(
set -euo pipefail

# ================================================================
# PSMC parameterization experiment
# Step 01: Extract hifiasm haplotypes and perform initial QC
# Individual: AMNH_21010
# ================================================================

# 1. directories
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
WORK="${PROJECT}/demography_PSMC_param_test"
HIFIASM="${PROJECT}/PacBio_Revio/hifiasm"
OUT="${WORK}/01_haplotypes"

mkdir -p "${OUT}"
cd "${OUT}"

PREFIX="Gloydius_ussuriensis_v1.asm.bp"


# 2. check required software
command -v samtools >/dev/null
command -v awk >/dev/null


# 3. extract haplotype sequences

for HAP in hap1 hap2
do
    echo
    echo "===== EXTRACTING ${HAP} ====="

    GFA="${HIFIASM}/${PREFIX}.${HAP}.p_ctg.gfa"
    FASTA="${OUT}/AMNH_21010.${HAP}.fa"

    test -s "${GFA}"

    awk -F '\t' '
        $1 == "S" {
            if ($3 == "*" || $3 == "") {
                print "ERROR: Missing sequence for " $2 > "/dev/stderr"
                exit 1
            }
            print ">" $2
            print $3
            n++
        }
        END {
            if (n == 0) exit 1
        }
    ' "${GFA}" > "${FASTA}.tmp"

    mv "${FASTA}.tmp" "${FASTA}"

    # index FASTA
    samtools faidx "${FASTA}"

    # retain original low-quality region annotations
    cp "${HIFIASM}/${PREFIX}.${HAP}.p_ctg.lowQ.bed" \
       "${OUT}/AMNH_21010.${HAP}.lowQ.bed"

    echo "Completed: ${HAP}"

done


# 4. calculate assembly statistics

echo
echo "===== HAPLOTYPE ASSEMBLY STATISTICS ====="

STATS="${OUT}/haplotype_assembly_stats.tsv"

printf "Haplotype\tContigs\tTotal_bp\tLargest_contig_bp\tN50_bp\tL50\tContigs_ge_1Mb\tContigs_ge_100kb\n" > "${STATS}"

for HAP in hap1 hap2
do
    FAI="${OUT}/AMNH_21010.${HAP}.fa.fai"

    cut -f2 "${FAI}" | sort -nr | \
    awk -v hap="${HAP}" '
        {
            len[NR] = $1
            total += $1

            if ($1 >= 1000000) n1mb++
            if ($1 >= 100000) n100kb++
        }
        END {
            for (i = 1; i <= NR; i++) {
                cumulative += len[i]

                if (cumulative >= total / 2) {
                    n50 = len[i]
                    l50 = i
                    break
                }
            }

            printf "%s\t%d\t%.0f\t%.0f\t%.0f\t%d\t%d\t%d\n",
                hap, NR, total, len[1], n50, l50, n1mb, n100kb
        }
    ' >> "${STATS}"

done

column -t -s $'\t' "${STATS}"


# 5. compare total haplotype assembly lengths

echo
echo "===== HAPLOTYPE LENGTH COMPARISON ====="

awk -F '\t' '
    NR == 2 {hap1 = $3}
    NR == 3 {hap2 = $3}
    END {
        mean = (hap1 + hap2) / 2
        diff = hap1 - hap2

        if (diff < 0) diff = -diff

        printf "Haplotype 1:       %.4f Gb\n", hap1 / 1e9
        printf "Haplotype 2:       %.4f Gb\n", hap2 / 1e9
        printf "Length difference: %.4f Mb\n", diff / 1e6
        printf "Relative difference: %.3f%%\n", 100 * diff / mean
    }
' "${STATS}"


# 6. inspect low-quality BED files

echo
echo "===== LOW-QUALITY REGION ANNOTATIONS ====="

for HAP in hap1 hap2
do
    BED="${OUT}/AMNH_21010.${HAP}.lowQ.bed"

    echo
    echo "----- ${HAP} -----"

    echo "First five entries:"
    head -n 5 "${BED}"

    echo
    echo "Number of BED entries:"
    wc -l "${BED}"

done


# 7. summarize low-quality region coverage

echo
echo "===== LOW-QUALITY REGION SUMMARY ====="

if command -v bedtools >/dev/null 2>&1
then

    LOWQ="${OUT}/haplotype_lowQ_stats.tsv"

    printf "Haplotype\tMerged_regions\tLowQ_bp\tAssembly_bp\tLowQ_percent\n" > "${LOWQ}"

    for HAP in hap1 hap2
    do
        BED="${OUT}/AMNH_21010.${HAP}.lowQ.bed"
        FAI="${OUT}/AMNH_21010.${HAP}.fa.fai"
        MERGED="${OUT}/AMNH_21010.${HAP}.lowQ.merged.bed"

        TOTAL=$(awk '{sum += $2} END {printf "%.0f", sum}' "${FAI}")

        # validate coordinates against FASTA index
        awk -v OFS='\t' '
            NR == FNR {
                len[$1] = $2
                next
            }
            /^#/ || NF == 0 {next}
            {
                if (!($1 in len) ||
                    $2 !~ /^[0-9]+$/ ||
                    $3 !~ /^[0-9]+$/ ||
                    $2 >= $3 ||
                    $3 > len[$1]) {

                    print "ERROR: Invalid BED record: " $0 > "/dev/stderr"
                    exit 1
                }

                print $1, $2, $3
            }
        ' "${FAI}" "${BED}" | \
        LC_ALL=C sort -k1,1 -k2,2n | \
        bedtools merge -i - > "${MERGED}"

        awk -v hap="${HAP}" -v total="${TOTAL}" '
            {
                bp += $3 - $2
            }
            END {
                printf "%s\t%d\t%.0f\t%.0f\t%.6f\n",
                    hap, NR, bp, total, 100 * bp / total
            }
        ' "${MERGED}" >> "${LOWQ}"

    done

    column -t -s $'\t' "${LOWQ}"

else
    echo "bedtools not available. Skipping merged lowQ coverage."
fi


# 8. check final output files

echo
echo "===== OUTPUT FILES ====="

ls -lh "${OUT}"

echo
echo "===== HAPLOTYPE EXTRACTION COMPLETE ====="

)
```

Next, let's prepare our reference genome. The sceript below will generate the following files in `demography_PSMC_param_test/00_reference`:
```sh
(
set -euo pipefail

# ================================================================
# PSMC parameterization experiment
# Step 02: Prepare reference genome and repeat masks
# Individual: AMNH_21010
# ================================================================


# 1. directories

PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
WORK="${PROJECT}/demography_PSMC_param_test"
EARLGREY="${PROJECT}/annotation/soft_masked/Gloydius_ussuriensis_EarlGrey/Gloydius_ussuriensis_summaryFiles"
OUT="${WORK}/00_reference"

SOFTMASKED="${EARLGREY}/Gloydius_ussuriensis.softmasked.fasta"
EARLGREY_BED="${EARLGREY}/Gloydius_ussuriensis.filteredRepeats.bed"

mkdir -p "${OUT}"
cd "${OUT}"


# 2. check input files and software

echo
echo "===== CHECK INPUT FILES ====="

test -s "${SOFTMASKED}"
test -s "${SOFTMASKED}.fai"
test -s "${EARLGREY_BED}"

ls -lh "${SOFTMASKED}" \
       "${SOFTMASKED}.fai" \
       "${EARLGREY_BED}"

command -v python3 >/dev/null
command -v samtools >/dev/null
command -v bedtools >/dev/null


# 3. retain links to original Earl Grey files

ln -sfn "${SOFTMASKED}" reference.softmasked.fa
ln -sfn "${SOFTMASKED}.fai" reference.softmasked.fa.fai
ln -sfn "${EARLGREY_BED}" reference.earlgrey.original.bed


# 4. generate uppercase reference and extract lowercase repeat coordinates

echo
echo "===== GENERATING REFERENCE AND REPEAT MASK ====="

python3 - "${SOFTMASKED}" <<'PY'
import sys
import re

source = sys.argv[1]
pattern = re.compile(rb"[a-z]+")

chrom = None
position = 0
pending = None

with open(source, "rb") as fin, \
     open("reference.full.fa", "wb") as fout, \
     open("reference.repeats.raw.bed", "w") as bed:

    def flush():
        global pending
        if pending is not None:
            bed.write(f"{chrom}\t{pending[0]}\t{pending[1]}\n")
            pending = None

    for line in fin:

        if line.startswith(b">"):
            flush()
            chrom = line[1:].split()[0].decode()
            position = 0
            fout.write(line)
            continue

        seq = line.strip()

        if not seq:
            continue

        fout.write(seq.upper() + b"\n")

        for match in pattern.finditer(seq):

            start = position + match.start()
            end = position + match.end()

            if pending is not None and pending[1] == start:
                pending = (pending[0], end)
            else:
                flush()
                pending = (start, end)

        position += len(seq)

    flush()

print("Uppercase reference and lowercase repeat mask generated.")
PY


# 5. index uppercase reference

echo
echo "===== INDEXING REFERENCE ====="

rm -f reference.full.fa.fai

samtools faidx reference.full.fa

# confirm that sequence names and lengths are unchanged

diff \
    <(cut -f1,2 "${SOFTMASKED}.fai") \
    <(cut -f1,2 reference.full.fa.fai)

echo "Reference sequence names and lengths: PASS"


# 6. merge lowercase-derived repeat intervals

echo
echo "===== MERGING REPEAT INTERVALS ====="

LC_ALL=C sort -k1,1 -k2,2n reference.repeats.raw.bed | \
    bedtools merge -i - > reference.repeats.bed

test -s reference.repeats.bed

rm -f reference.repeats.raw.bed

echo "Merged repeat intervals:"
wc -l reference.repeats.bed


# 7. validate original Earl Grey BED coordinates
# zero-length intervals are skipped
# all other invalid coordinates trigger an error

echo
echo "===== VALIDATING EARL GREY BED ====="

awk -v OFS='\t' '
    NR == FNR {
        len[$1] = $2
        next
    }

    /^#/ || NF == 0 {next}

    {
        if (!($1 in len) ||
            $2 !~ /^[0-9]+$/ ||
            $3 !~ /^[0-9]+$/ ||
            $2 > $3 ||
            $3 > len[$1]) {

            print "ERROR: Invalid BED record: " $0 > "/dev/stderr"
            exit 1
        }

        if ($2 == $3) {
            zero++
            next
        }

        valid++
        print $1, $2, $3
    }

    END {
        printf "Valid intervals: %d\n", valid > "/dev/stderr"
        printf "Zero-length intervals skipped: %d\n", zero > "/dev/stderr"
    }
' reference.full.fa.fai reference.earlgrey.original.bed | \
    LC_ALL=C sort -k1,1 -k2,2n | \
    bedtools merge -i - > reference.earlgrey.merged.bed

test -s reference.earlgrey.merged.bed

# remove temporary file from any interrupted previous run

rm -f reference.earlgrey.merged.bed.tmp


# 8. compare original Earl Grey BED with lowercase-derived mask

echo
echo "===== REPEAT MASK COMPARISON ====="

LOWERCASE_BP=$(
    awk '{bp += $3 - $2} END {printf "%.0f", bp}' \
        reference.repeats.bed
)

EARLGREY_BP=$(
    awk '{bp += $3 - $2} END {printf "%.0f", bp}' \
        reference.earlgrey.merged.bed
)

LOWERCASE_ONLY=$(
    bedtools subtract -sorted \
        -a reference.repeats.bed \
        -b reference.earlgrey.merged.bed | \
    awk '{bp += $3 - $2} END {printf "%.0f", bp}'
)

EARLGREY_ONLY=$(
    bedtools subtract -sorted \
        -a reference.earlgrey.merged.bed \
        -b reference.repeats.bed | \
    awk '{bp += $3 - $2} END {printf "%.0f", bp}'
)

{
    printf "Metric\tBases\n"
    printf "Lowercase_mask_bp\t%s\n" "${LOWERCASE_BP}"
    printf "EarlGrey_BED_bp\t%s\n" "${EARLGREY_BP}"
    printf "Lowercase_only_bp\t%s\n" "${LOWERCASE_ONLY}"
    printf "EarlGrey_only_bp\t%s\n" "${EARLGREY_ONLY}"
} > reference.repeat_mask_comparison.tsv

column -t -s $'\t' reference.repeat_mask_comparison.tsv

if [[ "${LOWERCASE_ONLY}" == "0" && "${EARLGREY_ONLY}" == "0" ]]
then
    echo "Repeat mask concordance: PASS"
else
    echo "WARNING: Repeat masks are not identical."
fi

echo "Downstream repeat mask: reference.repeats.bed"
echo "Source: lowercase regions of Earl Grey softmasked FASTA"


# 9. identify autosomes

echo
echo "===== REFERENCE SEQUENCES ====="

cut -f1,2 reference.full.fa.fai

echo
echo "===== IDENTIFYING AUTOSOMES ====="

awk '
    tolower($1) ~ /(^|_)chr[0-9]+$/ {
        print $1
    }
' reference.full.fa.fai > reference.autosomes.txt

cat reference.autosomes.txt

N_AUTO=$(wc -l < reference.autosomes.txt)

echo
echo "Number of autosomes identified: ${N_AUTO}"

if [[ "${N_AUTO}" -ne 17 ]]
then
    echo "ERROR: Expected 17 autosomes."
    echo "Check chromosome naming scheme."
    exit 1
fi

echo "Autosome count: PASS"


# 10. generate autosomal coordinates

echo
echo "===== GENERATING AUTOSOMAL BED ====="

awk -v OFS='\t' '
    NR == FNR {
        keep[$1] = 1
        next
    }

    $1 in keep {
        print $1, 0, $2
    }
' reference.autosomes.txt reference.full.fa.fai | \
    LC_ALL=C sort -k1,1 -k2,2n \
    > reference.autosomes.bed

column -t reference.autosomes.bed


# 11. extract autosomal repeat mask

echo
echo "===== EXTRACTING AUTOSOMAL REPEAT MASK ====="

bedtools intersect -sorted \
    -a reference.repeats.bed \
    -b reference.autosomes.bed \
    > reference.autosomes.repeats.bed

test -s reference.autosomes.repeats.bed

echo "Autosomal repeat intervals:"
wc -l reference.autosomes.repeats.bed


# 12. calculate per-chromosome repeat statistics

echo
echo "===== AUTOSOMAL REPEAT STATISTICS ====="

awk -v OFS='\t' '
    BEGIN {
        print "Chromosome", "Total_bp", "Repeat_bp", "Nonrepeat_bp", "Repeat_percent"
    }

    FILENAME == ARGV[1] {
        repeat_bp[$1] += $3 - $2
        next
    }

    {
        chr = $1
        total = $3 - $2
        repeats = repeat_bp[chr] + 0
        nonrepeat = total - repeats

        printf "%s\t%.0f\t%.0f\t%.0f\t%.4f\n",
            chr,
            total,
            repeats,
            nonrepeat,
            100 * repeats / total

        total_bp += total
        total_repeat += repeats
    }

    END {
        if (total_bp > 0) {
            printf "TOTAL\t%.0f\t%.0f\t%.0f\t%.4f\n",
                total_bp,
                total_repeat,
                total_bp - total_repeat,
                100 * total_repeat / total_bp
        }
    }
' reference.autosomes.repeats.bed reference.autosomes.bed \
    > reference.autosomes.stats.tsv

column -t -s $'\t' reference.autosomes.stats.tsv


# 13. summarize reference length and repeat coverage

echo
echo "===== REFERENCE SUMMARY ====="

awk '
    {bp += $2}
    END {
        printf "Full reference:       %.0f bp (%.4f Gb)\n",
            bp, bp / 1e9
    }
' reference.full.fa.fai

awk '
    {bp += $3 - $2}
    END {
        printf "Autosomal reference:  %.0f bp (%.4f Gb)\n",
            bp, bp / 1e9
    }
' reference.autosomes.bed

awk '
    {bp += $3 - $2}
    END {
        printf "Autosomal repeats:    %.0f bp (%.4f Gb)\n",
            bp, bp / 1e9
    }
' reference.autosomes.repeats.bed

awk -F '\t' '
    $1 == "TOTAL" {
        printf "Autosomal nonrepeats: %.0f bp (%.4f Gb)\n",
            $4, $4 / 1e9
        printf "Repeat fraction:      %.4f%%\n", $5
        printf "Nonrepeat fraction:   %.4f%%\n", 100 - $5
    }
' reference.autosomes.stats.tsv


# 14. check software availability

echo
echo "===== SOFTWARE AVAILABILITY ====="

for TOOL in \
    run-dipcall \
    minimap2 \
    samtools \
    bcftools \
    bedtools \
    bedtk \
    seqtk \
    psmc \
    fq2psmcfa \
    make
do
    printf "%-20s" "${TOOL}"
    command -v "${TOOL}" || echo "Not in PATH"
done


# 15. print haplotype assembly statistics

echo
echo "===== HAPLOTYPE ASSEMBLY STATISTICS ====="

column -t -s $'\t' \
    "${WORK}/01_haplotypes/haplotype_assembly_stats.tsv"

echo
echo "===== HAPLOTYPE LOW-QUALITY REGION SUMMARY ====="

column -t -s $'\t' \
    "${WORK}/01_haplotypes/haplotype_lowQ_stats.tsv"


# 16. verify final output files

echo
echo "===== FINAL OUTPUT VALIDATION ====="

for FILE in \
    reference.full.fa \
    reference.full.fa.fai \
    reference.repeats.bed \
    reference.earlgrey.merged.bed \
    reference.repeat_mask_comparison.tsv \
    reference.autosomes.txt \
    reference.autosomes.bed \
    reference.autosomes.repeats.bed \
    reference.autosomes.stats.tsv
do
    test -s "${FILE}"
    printf "PASS: %s\n" "${FILE}"
done

echo
echo "===== OUTPUT FILES ====="

ls -lh "${OUT}"

echo
echo "===== REFERENCE PREPARATION COMPLETE ====="

)
```
Here are the output files and their purpose:
| Output file | Purpose |
|---|---|
| `reference.full.fa` | Uppercase reference for Dipcall |
| `reference.full.fa.fai` | Reference index |
| `reference.repeats.bed` | Merged repeat mask |
| `reference.autosomes.txt` | Names of the 17 autosomes |
| `reference.autosomes.bed` | Autosomal coordinates |
| `reference.autosomes.repeats.bed` | Autosomal repeat mask |
| `reference.autosomes.stats.tsv` | Per-chromosome masking statistics |

### Step 2: Install and run `dipcall`
Let's create a new conda environment for dipcall and install it there:
```sh
conda create -n dipcall \
    -c conda-forge \
    -c bioconda \
    --strict-channel-priority \
    dipcall=0.3 \
    samtools \
    bcftools \
    bedtools \
    seqtk \
    make \
    python
```

Let's activate the environment and check the executables:
```sh
conda activate dipcall

for TOOL in run-dipcall minimap2 samtools bcftools bedtools bedtk htsbox k8 seqtk make
do
    printf "%-20s" "${TOOL}"
    command -v "${TOOL}" || echo "Not in PATH"
done

run-dipcall
```

Now, let's run dipcall. Dipcall identifies confidently diploid regions using the following default alignment criteria:
- An alignment of at least 50 kb from each haplotype.
- Mapping quality of at least 5 for both qualifying alignments.
- No additional overlapping alignments of at least 10 kb within either haplotype.

These criteria help exclude ambiguous, duplicated and incompletely represented genomic regions.

We will use the default asm5 minimap2 alignment preset and the -a option, which allows variant calling regardless of chromosome naming conventions. We will not use the human-specific pseudoautosomal region option (-x).

These are the input files:
| Input file | Purpose |
|---|---|
| `00_reference/reference.full.fa` | Complete uppercase chromosome-level reference |
| `01_haplotypes/AMNH_21010.hap1.fa` | Hifiasm haplotype 1 |
| `01_haplotypes/AMNH_21010.hap2.fa` | Hifiasm haplotype 2 |
| `00_reference/reference.autosomes.bed` | Autosomal coordinates |
| `00_reference/reference.autosomes.repeats.bed` | Autosomal repeat mask |

Now, run dipcall with the script below:
```sh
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
```