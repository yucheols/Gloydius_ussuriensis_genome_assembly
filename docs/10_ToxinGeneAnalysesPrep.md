## 10) Preparation for toxin gene analyses
In this section, we will focus on data preparation to investigate the chromosomal microsynteny and phylogenetic relationships of two major snake venom components: snake venom metalloproteinases (SVMPs) and phospholipases A2 (PLA2s). In addition to our focal species, *Gloydius ussuriensis*, we will use four comparison taxa: *G. shedaoensis*, *Crotalus adamanteus*, *Cerastes gasperettii*, and *Naja naja*.

For *G. ussuriensis*, we will use our previously curated ToxCodAn-Genome annotations. For *C. adamanteus*, *C. gasperettii*, and *N. naja*, we will leverage published toxin gene annotations and/or genomic coordinate catalogs. For *G. shedaoensis*, we will use the ToxCodAn-Genome predictions I generated, supplemented by homology-based searches and the general genome annotation.

One thing to point out for *C. adamanteus*: The assembly we used for chromosomal macrosynteny was from Hogan et al. (2024). However, Nachtigall et al. (2025) subsequently generated another chromosome-level, haplotype-resolved assembly. While these two genomes come from the same individual and the same PacBio data, the latter had higher Hi-C coverage. This is therefore preferable for our toxin gene analyses. We will use the primary assembly from Nachtigall et al. (2025).

Standardized homology searches will be conducted to assess existing gene models, identify potentially overlooked toxin homologs, and facilitate consistent toxin gene classification. For comparative microsynteny, we will primarily focus on chromosomally resolved toxin gene clusters and their conserved flanking genes.

As explained below, our preliminary investigation revealed that the SVMP gene cluster of *G. shedaoensis* is likely incompletely resolved in its current genome assembly. We will therefore exclude this species from SVMP microsynteny but retain it for PLA2 microsynteny.

### Step 0: Set up directory structure and link relevant data
The directory name we will use here is `toxin_microsynteny_v2`. This is a second version because I ended up scrapping the initial workflow I built. Run the script below to set up our directory structure and link existing data to the new workflow. This can be run directly on Mendel.

**Note (December 22, 2026):** For the final comparative microsynteny analyses, we will use the updated [funannotate v2 structural annotation](https://github.com/yucheols/Gloydius_ussuriensis_genome_assembly/blob/main/docs/NOTE_funannotate_predict_v2.md#re-running-funannotate-gene-prediction-with-modified-parameters-and-supplied-protein-evidence) generated without GeneMark for *G. ussuriensis*. The directory setup below reflects the original annotation used during our preliminary investigation. We will update the corresponding symbolic link and repeat the assembly-annotation compatibility checks once the revised structural annotation is available. Our previously curated ToxCodAn-Genome annotations will be retained.
```sh
#!/bin/bash

# ================================================================
# initialize directories and link existing reference files
# ================================================================

# 1. directories
PROJECT='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo'
ROOT="${PROJECT}/synteny/toxin_microsynteny_v2"
REF="${ROOT}/00_reference"
ASSEMBLIES="${PROJECT}/synteny/assemblies_synteny"
TOXCODAN="${PROJECT}/annotation/toxin_gene_annotation_RNAdata_added/SRR35908235_ToxCodAn-Genome"
FUNANNOTATE="${PROJECT}/annotation/funannotate/annotate_results"
CURATED="${TOXCODAN}/all120_QC/curation/exports"

# 2. create workflow directories
mkdir -p "${ROOT}"/{00_reference,01_query,02_discovery,03_homology,04_curation,05_classification,06_microsynteny,scripts/outfiles}

for SP in G_ussuriensis G_shedaoensis C_adamanteus C_gasperettii N_naja; do
    mkdir -p "${REF}/${SP}"
done

# 3. function for safely linking existing files
link_file() {

    local SOURCE="$1"
    local DEST="$2"

    if [[ ! -f "${SOURCE}" ]]; then
        echo "MISSING: ${SOURCE}"
    elif [[ -e "${DEST}" || -L "${DEST}" ]]; then
        echo "EXISTS: ${DEST}"
    else
        ln -s "${SOURCE}" "${DEST}"
        echo "LINKED: ${DEST}"
    fi
}

# 4. G. ussuriensis
DEST="${REF}/G_ussuriensis"

link_file \
    "${PROJECT}/final_assembly/curated/Gloydius_ussuriensis_AMNH_21010_curated_scaffold11_split.fa" \
    "${DEST}/genome.fa"

link_file \
    "${FUNANNOTATE}/Gloydius_ussuriensis_AMNH_21010.gff3" \
    "${DEST}/general_annotation.gff3"

for FILE in toxin_annotation.gtf toxin_annotation.tsv toxin_annotation_cds.fasta toxin_annotation_pep.fasta annotation_warning.txt annotation_removed.txt; do
    link_file "${TOXCODAN}/${FILE}" "${DEST}/${FILE}"
done

# link curated toxin annotations
for FILE in core_candidates.gtf core_candidates.cds.fasta core_candidates.pep.fasta curated_nonredundant.gtf curated_nonredundant.cds.fasta curated_nonredundant.pep.fasta curated_family_counts.tsv; do
    link_file "${CURATED}/${FILE}" "${DEST}/${FILE}"
done

# 5. G. shedaoensis
DEST="${REF}/G_shedaoensis"
SOURCE="${ASSEMBLIES}/Gloydius_shedaoensis"

link_file "${SOURCE}/Gloydius_shedaoensis.genome.fa" "${DEST}/genome.fa"
link_file "${SOURCE}/Gloydius_shedaoensis.annotation.gff3" "${DEST}/general_annotation.gff3"
link_file "${SOURCE}/Gloydius_shedaoensis.protein.faa" "${DEST}/general_proteins.faa"
link_file "${SOURCE}/Gloydius_shedaoensis.genome.fa.fai" "${DEST}/genome.fa.fai"

# 6. C. gasperettii
DEST="${REF}/C_gasperettii"
SOURCE="${ASSEMBLIES}/Cerastes_gasperettii"

link_file "${SOURCE}/Cerastes_gasperettii.genome.fa" "${DEST}/genome.fa"
link_file "${SOURCE}/Cerastes_gasperettii.annotation.gff3" "${DEST}/general_annotation.gff3"

# 7. N. naja
DEST="${REF}/N_naja"
SOURCE="${ASSEMBLIES}/Naja_naja"

link_file "${SOURCE}/Naja_naja.genome.fa" "${DEST}/genome.fa"
link_file "${SOURCE}/Naja_naja.annotation.gff3" "${DEST}/general_annotation.gff3"

# 8. inspect linked files
ls -lhR "${REF}"

echo -e "\n===== BROKEN SYMBOLIC LINKS ====="
find "${REF}" -xtype l
```

For *G. ussuriensis*, we will retain both the core and nonredundant toxin annotation sets. The core set will primarily be used to establish our initial query sequences, whereas the nonredundant set will also be examined to identify disrupted or incomplete gene models.

For the comparison species, we will retain the general genome annotations in addition to the toxin-specific annotations, as these will be needed to identify conserved flanking genes and potentially overlooked toxin homologs.

### Step 1: Data acquisition & prep
#### C. adamanteus
Run the script below to download the primary genome assembly, general genome annotation, and toxin gene annotations from Nachtigall et al. (2025).
```sh
#!/bin/bash

# 1. directories
ROOT='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2/00_reference/C_adamanteus'

cd "${ROOT}"

URL='https://ndownloader.figshare.com'

# 2. file download function
download_file() {

    local DOWNLOAD_URL="$1" FILE="$2"
    local -a CHECK

    case "${FILE}" in
        *.zip) CHECK=(unzip -tq) ;;
        *.gz) CHECK=(gzip -t) ;;
    esac

    if [[ -s "${FILE}" ]] && "${CHECK[@]}" "${FILE}" > /dev/null 2>&1; then
        echo "Already downloaded and validated: ${FILE}"
        return 0
    fi

    echo "Downloading: ${FILE}"

    curl -fL --retry 2 --connect-timeout 30 "${DOWNLOAD_URL}" -o "${FILE}.part" || return 1

    [[ -s "${FILE}.part" ]] || return 1

    "${CHECK[@]}" "${FILE}.part" || return 1

    mv "${FILE}.part" "${FILE}"
}

# 3. curated toxin annotation
download_file "${URL}/articles/26526730/versions/1" "Cadam_toxin_annotation.zip"

# 4. funannotate general annotation
download_file "${URL}/articles/26526748/versions/1" "Cadam_funannotate.zip"

# 5. primary genome assembly
download_file "${URL}/files/45450430" "Cadam_primary_chromosomes.fasta.gz"

# 6. inspect downloaded files
ls -lh

unzip -l Cadam_toxin_annotation.zip
unzip -l Cadam_funannotate.zip

zcat Cadam_primary_chromosomes.fasta.gz | grep '^>'
```

Decompress the files after downloading and standardize their filenames using symbolic links.
```sh
# 1. directories
ROOT='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2/00_reference/C_adamanteus'

cd "${ROOT}"

# 2. extract primary toxin annotation
unzip -n Cadam_toxin_annotation.zip Cadam_primary_toxin_annotation.gtf.gz

# 3. extract primary funannotate annotation
mapfile -t FILES < <(unzip -Z1 Cadam_funannotate.zip | grep -Ei 'primary.*\.(gff3?|gtf)(\.gz)?$')

if [[ ${#FILES[@]} -gt 0 ]]; then
    unzip -n Cadam_funannotate.zip "${FILES[@]}"
else
    echo "ERROR: Primary annotation not found"
fi

# 4. decompress primary genome and annotations
for FILE in Cadam_primary_chromosomes.fasta.gz Cadam_primary_toxin_annotation.gtf.gz "${FILES[@]}"; do

    if [[ "${FILE}" == *.gz && ! -s "${FILE%.gz}" ]]; then
        gunzip -k "${FILE}"
    fi

done

# 5. standardize reference filenames
ln -sfn Cadam_primary_chromosomes.fasta genome.fa
ln -sfn Cadam_primary_chromosomes.funannotate.gff general_annotation.gff3
ln -sfn Cadam_primary_toxin_annotation.gtf toxin_annotation.gtf

# 6. inspect files
ls -lh
grep '^>' genome.fa
head -n 10 toxin_annotation.gtf

find . -xtype l
```

One thing to keep in mind is that Nachtigall et al. (2025) generated haplotype-resolved assemblies and identified structural variation within the SVMP cluster. Our microsynteny analysis will focus on the primary assembly, and the resulting toxin gene counts should therefore be interpreted as those of the selected reference assembly.

#### C. gasperettii
Run the script below to obtain supplementary data from the original genome assembly paper by Mochales-Riaño et al. (2025).

```sh
ROOT='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2'

cd "${ROOT}/00_reference/C_gasperettii"

URL='https://s3.ap-northeast-1.wasabisys.com/gigadb-datasets/live/pub/10.5524/102001_103000/102647'

# 1. curated genome annotation
wget -c "${URL}/annotation/curated_annotation.gff"

# 2. coding sequences
wget -c "${URL}/annotation/Cgasperettii.cds"

# 3. protein sequences
wget -c "${URL}/annotation/coding_proteins.fa"

# 4. svmp supplementary data
wget -c "${URL}/alignment/SVMP/SVMP.csv"

# 5. pla2 supplementary data
wget -c "${URL}/alignment/PLA/PLA2.csv"

# 6. inspect files
ls -lh
```

After examining the downloaded annotation, I confirmed that the annotation we previously used for chromosomal macrosynteny corresponds to the same curated genome annotation. The previously acquired annotation also has sequence identifiers that are compatible with our local genome assembly.

We will therefore continue to use the existing `general_annotation.gff3` linked in Step 0 rather than replace it with the newly downloaded `curated_annotation.gff`. The supplementary files downloaded here will be retained as reference material for toxin gene identification and classification.

#### N. naja
Use the script below to download the toxin gene catalog from Suryamohan et al. (2020).

```sh
ROOT='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2'

cd "${ROOT}/00_reference/N_naja"

wget -c \
    'https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-019-0559-8/MediaObjects/41588_2019_559_MOESM3_ESM.xlsx' \
    -O Suryamohan_2020_supplementary_tables.xlsx

ls -lh Suryamohan_2020_supplementary_tables.xlsx

file Suryamohan_2020_supplementary_tables.xlsx
```

We will primarily use Supplementary Tables 6b and 6c to identify the published SVMP and PLA2 gene models and their associated genomic coordinates.

#### G. shedaoensis
Since we do not have a separately curated toxin gene annotation for this species, I initially ran ToxCodAn-Genome using the entire genome assembly of *G. shedaoensis*.

However, the genome contains numerous unplaced scaffolds in addition to explicitly designated chromosomes. So I reran ToxCodAn-Genome using only the chromosomal sequences to determine which toxin gene models are placed on these chromosomes.

The chromosome-only genome assembly and the corresponding ToxCodAn-Genome predictions are stored in:
```sh
/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/toxin_gene_annotation_Gshe
```

Run the script below to link these files to our current workflow.
```sh
# 1. directories
PROJECT='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo'
REF="${PROJECT}/synteny/toxin_microsynteny_v2/00_reference"
GSHE="${PROJECT}/annotation/toxin_gene_annotation_Gshe"

cd "${REF}/G_shedaoensis"

# 2. link chromosome-only genome
ln -sfn "${GSHE}/Gloydius_shedaoensis.chromosome_only.genome.fa" chromosome_only.genome.fa

# 3. link chromosome-only toxcodan annotations
for FILE in toxin_annotation.gtf toxin_annotation_cds.fasta toxin_annotation_pep.fasta annotation_warning.txt annotation_removed.txt; do

    if [[ -f "${GSHE}/${FILE}" ]]; then
        ln -sfn "${GSHE}/${FILE}" "${FILE}"
    else
        echo "MISSING: ${GSHE}/${FILE}"
    fi

done

# 4. inspect linked files
ls -lh

find . -xtype l
```
Note that `genome.fa` refers to the original full genome assembly, whereas `chromosome_only.genome.fa` contains only explicitly designated chromosomes. We will retain both files.

#### Verify assembly-annotation compatibility across species
Before conducting homology searches or extracting toxin gene models, we need to make sure that the genome assemblies and their associated annotations use the same sequence identifiers.

The script below checks for annotation sequence IDs absent from the corresponding genome, annotation coordinates extending beyond genomic sequence boundaries, and invalid genomic coordinates.
```sh
# 1. directories
REF='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2/00_reference'

cd "${REF}"

# 2. verify assembly-annotation compatibility
python3 - <<'PY'
from pathlib import Path

species = {
    "G_ussuriensis": ["general_annotation.gff3", "core_candidates.gtf", "curated_nonredundant.gtf"],
    "G_shedaoensis": ["general_annotation.gff3"],
    "C_adamanteus": ["general_annotation.gff3", "toxin_annotation.gtf"],
    "C_gasperettii": ["general_annotation.gff3"],
    "N_naja": ["general_annotation.gff3"]
}

for sp, annotations in species.items():

    print(f"\n===== {sp} =====", flush=True)

    lengths = {}

    with open(Path(sp) / "genome.fa", "rb") as f:

        for line in f:

            if line.startswith(b">"):
                seqid = line[1:].split()[0].decode()
                lengths[seqid] = 0
            else:
                lengths[seqid] += len(line.strip())

    print("Genome sequences:", len(lengths))

    for annotation in annotations:

        ids, missing = set(), set()
        total = invalid = outside = 0

        with open(Path(sp) / annotation) as f:

            for line in f:

                if line.startswith("##FASTA"):
                    break

                if line.startswith("#") or not line.strip():
                    continue

                fields = line.rstrip().split("\t")

                if len(fields) != 9:
                    continue

                seqid = fields[0]
                start, end = int(fields[3]), int(fields[4])

                total += 1
                ids.add(seqid)

                if start < 1 or end < start:
                    invalid += 1

                if seqid not in lengths:
                    missing.add(seqid)
                elif end > lengths[seqid]:
                    outside += 1

        print("\nAnnotation:", annotation)
        print("Annotation records:", total)
        print("Annotation sequence IDs:", len(ids))
        print("Unmatched sequence IDs:", len(missing))
        print("Out-of-bound records:", outside)
        print("Invalid coordinates:", invalid)
        print("Status:", "PASS" if total and not (missing or outside or invalid) else "REVIEW")

PY
```

All eight annotation files examined here passed these compatibility checks.

| Species | Genome sequences | Unmatched sequence IDs | Out-of-bound records | Invalid coordinates |
|---|---:|---:|---:|---:|
| G. ussuriensis | 19 | 0 | 0 | 0 |
| G. shedaoensis | 710 | 0 | 0 | 0 |
| C. adamanteus | 19 | 0 | 0 | 0 |
| C. gasperettii | 222 | 0 | 0 | 0 |
| N. naja | 1,897 | 0 | 0 | 0 |

This confirms that the locally available genome assemblies and annotations are compatible in terms of sequence identifiers and genomic coordinate bounds. Note that this does not necessarily mean that toxin gene models from separate annotation catalogs correspond to one another.

#### Validate and inventory chromosome-only G. shedaoensis toxin annotations
Since the new ToxCodAn-Genome predictions for *G. shedaoensis* were generated using only explicitly designated chromosomes, we will conduct an additional compatibility check to make sure that the retained chromosomal sequences are identical to their counterparts in the full genome assembly.

We will also inspect the recovered SVMP and PLA2 gene models, including their CDS and protein lengths, genomic coordinates, start and stop codons, internal stop codons, translation consistency, and annotation warnings.
```sh
# 0. activate conda env
conda activate funannotate

# 1. directories
REF='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2/00_reference'

cd "${REF}/G_shedaoensis"

# 2. verify chromosome-only genome and toxin annotations
python - <<'PY'
import re
import hashlib
from collections import defaultdict, Counter
from Bio import SeqIO
from Bio.Seq import Seq

# 2.1. obtain fasta sequence lengths and hashes
def fasta_stats(path, targets=None):

    records = {}
    seqid = None
    length = 0
    digest = None

    with open(path, "rb") as f:

        for line in f:

            if line.startswith(b">"):

                if digest is not None:
                    records[seqid] = (length, digest.hexdigest())

                seqid = line[1:].split()[0].decode()
                length = 0
                digest = hashlib.sha256() if targets is None or seqid in targets else None

            elif digest is not None:

                seq = b"".join(line.split()).upper()
                length += len(seq)
                digest.update(seq)

    if digest is not None:
        records[seqid] = (length, digest.hexdigest())

    return records

chromosomes = fasta_stats("chromosome_only.genome.fa")
full = fasta_stats("genome.fa", set(chromosomes))

missing = set(chromosomes) - set(full)
different = [x for x in chromosomes if x in full and chromosomes[x] != full[x]]

print("\n===== CHROMOSOME-ONLY GENOME =====")
print("Retained chromosomes:", len(chromosomes))
print("Missing sequences:", len(missing))
print("Different sequences:", len(different))

for seqid, (length, digest) in chromosomes.items():
    print(seqid, length, sep="\t")

if not chromosomes or missing or different:
    raise SystemExit("Genome compatibility check failed.")

# 2.2. verify toxin annotation coordinates
models = defaultdict(list)
total = invalid = outside = 0
unmatched = set()
annotated = set()

with open("toxin_annotation.gtf") as f:

    for line in f:

        if line.startswith("#") or not line.strip():
            continue

        r = line.rstrip().split("\t")

        if len(r) != 9:
            continue

        seqid = r[0]
        start, end = int(r[3]), int(r[4])

        total += 1
        annotated.add(seqid)

        if start < 1 or end < start:
            invalid += 1

        if seqid not in chromosomes:
            unmatched.add(seqid)
        elif end > chromosomes[seqid][0]:
            outside += 1

        if r[2] == "CDS":

            match = re.search(r'gene_id\s+"((SVMP|PLA2)-[^"]+)"', r[8])

            if match:
                models[match.group(1)].append(r)

print("\n===== ANNOTATION COMPATIBILITY =====")
print("Annotation records:", total)
print("Annotated chromosomes:", len(annotated))
print("Unmatched sequence IDs:", len(unmatched))
print("Out-of-bound records:", outside)
print("Invalid coordinates:", invalid)

if not total or unmatched or outside or invalid:
    raise SystemExit("Annotation compatibility check failed.")

# 3. read cds and protein sequences
cds = SeqIO.to_dict(SeqIO.parse("toxin_annotation_cds.fasta", "fasta"))
pep = SeqIO.to_dict(SeqIO.parse("toxin_annotation_pep.fasta", "fasta"))

# 4. inspect svmp and pla2 gene models
print("\n===== SVMP AND PLA2 INVENTORY =====")
print("Gene_ID\tChromosome\tStart\tEnd\tStrand\tCDS_segments\tGTF_bp\tFASTA_bp\tProtein_aa\tStart_codon\tStop_codon\tInternal_stops\tTranslation_match")

signatures = defaultdict(list)

for gene, records in sorted(models.items()):

    chrom = records[0][0]
    strand = records[0][6]

    start = min(int(r[3]) for r in records)
    end = max(int(r[4]) for r in records)
    length = sum(int(r[4]) - int(r[3]) + 1 for r in records)

    cds_seq = str(cds[gene].seq).upper() if gene in cds else ""
    pep_seq = str(pep[gene].seq) if gene in pep else ""

    signature = tuple(sorted((r[0], int(r[3]), int(r[4]), r[6]) for r in records))
    signatures[signature].append(gene)

    if cds_seq and len(cds_seq) % 3 == 0:

        translated = str(Seq(cds_seq).translate())
        internal = translated[:-1].count("*") if translated.endswith("*") else translated.count("*")
        match = translated.rstrip("*") == pep_seq.rstrip("*") if pep_seq else "MISSING"

    else:

        internal = "NA"
        match = "FRAME_ERROR" if cds_seq else "MISSING"

    print(gene, chrom, start, end, strand, len(records), length, len(cds_seq), len(pep_seq.rstrip("*")), cds_seq[:3], cds_seq[-3:], internal, match, sep="\t")

# 5. inspect redundant annotations
print("\n===== IDENTICAL CDS COORDINATE MODELS =====")

duplicates = [genes for genes in signatures.values() if len(genes) > 1]

for genes in duplicates:
    print(", ".join(genes))

if not duplicates:
    print("None")

# 6. summarize gene counts
print("\n===== ANNOTATION COUNTS =====")
print(dict(Counter(g.split("-")[0] for g in models)))

PY

# 7. inspect annotation warnings
grep -iE 'SVMP|PLA2' annotation_warning.txt || echo "No SVMP or PLA2 warnings"

# 8. inspect removed annotations
grep '^#' annotation_removed.txt | grep -iE 'SVMP|PLA2' || echo "No SVMP or PLA2 removal headers"
```

The chromosome-only genome retained 19 chromosomal sequences, all of which were identical to their counterparts in the full genome assembly.

The new ToxCodAn-Genome annotation contained 277 records distributed across 14 chromosomes. There were no unmatched sequence identifiers or invalid genomic coordinates.

However, only one SVMP and two PLA2 gene models were recovered from this chromosome-only run.

| Gene ID | Chromosome | Start | End | Strand | CDS length | Protein length |
|---|---|---:|---:|:---:|---:|---:|
| SVMP-1 | GWHBWDU00000013 | 16828413 | 16852744 | − | 1839 | 612 |
| PLA2-1 | GWHBWDU00000018 | 7771779 | 7773153 | − | 435 | 144 |
| PLA2-2 | GWHBWDU00000018 | 7776041 | 7777615 | + | 417 | 138 |

All three gene models contained canonical start and stop codons, lacked internal stop codons, and exhibited consistent CDS-protein translations. No coordinate-identical gene models or SVMP/PLA2 annotation warnings were detected.

The initial ToxCodAn-Genome run using the entire genome assembly recovered seven SVMP annotations and two PLA2 annotations. However, SVMP-4 and SVMP-5 from this initial run had identical genomic boundaries, strands, CDS segment counts, and CDS lengths, suggesting that these may represent redundant annotations. More importantly, the seven SVMP annotations were distributed across three assembly sequences, two of which were unplaced scaffolds (GWHBWDU00000186 and GWHBWDU00000187).

The results from the two ToxCodAn-Genome runs can be summarized like so:
| Input genome | SVMP annotations | Provisional SVMP loci | PLA2 annotations |
|---|---:|---:|---:|
| Full genome assembly | 7 | 6 | 2 |
| Chromosome-only genome | 1 | 1 | 2 |

This means that the smaller number of chromosomally resolved SVMPs could reflect assembly fragmentation or incomplete annotation rather than genuine biological contraction of the SVMP repertoire.

#### Preliminary homology searches for SVMP and PLA2 in G. shedaoensis
Given the unexpectedly small number of recovered SVMP gene models, I conducted preliminary tBLASTn searches to determine whether additional SVMP homologs occur on the chromosome containing SVMP-1. I also conducted the same analysis for the chromosome containing the two annotated PLA2 genes.

For these analyses, I used the 17 curated SVMP proteins and five curated venom PLA2 proteins from *G. ussuriensis* as queries. Note that PLA2-1 from *G. ussuriensis* was excluded because we previously reclassified this gene as a PLA2 inhibitor-like protein.

The two preliminary searches can be consolidated into the script below. This script does not generate any additional files and can be run directly on Mendel.
```sh
# 0. activate conda env
conda activate funannotate

(
set -euo pipefail

# 1. directories
PROJECT='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo'
REF="${PROJECT}/synteny/toxin_microsynteny_v2/00_reference"

GENOME="${REF}/G_shedaoensis/genome.fa"
PROTEINS="${REF}/G_ussuriensis/core_candidates.pep.fasta"

[[ -s "${GENOME}.fai" ]] || { echo "ERROR: Genome FASTA index missing"; exit 1; }

# 2. conduct preliminary homology searches
for FAMILY in SVMP PLA2; do

    if [[ "${FAMILY}" == "SVMP" ]]; then

        CHR='GWHBWDU00000013'
        PATTERN='^>SVMP-'
        EXPECTED=17

    else

        CHR='GWHBWDU00000018'
        PATTERN='^>PLA2-(2|3|5|6|7)$'
        EXPECTED=5

    fi

    QUERY=$(awk -v pattern="${PATTERN}" '/^>/{keep=($1 ~ pattern)} keep' "${PROTEINS}")

    NQUERY=$(printf '%s\n' "${QUERY}" | grep -c '^>')

    echo -e "\n===== ${FAMILY} ====="
    echo "Target chromosome: ${CHR}"
    echo "Number of query proteins: ${NQUERY}"

    [[ "${NQUERY}" -eq "${EXPECTED}" ]] || { echo "Unexpected query count"; exit 1; }

    # 3. run tblastn
    printf '%s\n' "${QUERY}" | tblastn \
        -query - \
        -subject <(samtools faidx "${GENOME}" "${CHR}") \
        -evalue 1e-5 \
        -seg yes \
        -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen' | \
    python -c '

import sys
from collections import defaultdict

family = sys.argv[1]

known = {
    "SVMP": {
        "SVMP-1": (16828413, 16852744, "-")
    },
    "PLA2": {
        "PLA2-1": (7771779, 7773153, "-"),
        "PLA2-2": (7776041, 7777615, "+")
    }
}[family]

regions = defaultdict(list)
total = 0

# 4. parse blast hits
for line in sys.stdin:

    r = line.rstrip().split("\t")

    query = r[0]
    identity = float(r[2])
    length = int(r[3])
    qstart, qend = int(r[4]), int(r[5])
    sstart, send = int(r[6]), int(r[7])
    evalue = float(r[8])
    bitscore = float(r[9])
    qlen = int(r[10])

    start, end = sorted([sstart, send])
    strand = "+" if sstart <= send else "-"

    status = "Outside_known_loci"

    for gene, (left, right, direction) in known.items():

        if start <= right and end >= left:

            status = gene if strand == direction else gene + "_opposite_strand"
            break

    regions[(strand, status)].append(
        (start, end, query, identity, length, evalue, bitscore, qstart, qend, qlen)
    )

    total += 1

# 5. group nearby hits
print("\n===== GENOMIC HIT REGIONS =====")
print("Start\tEnd\tStrand\tQueries\tHSPs\tIdentity_pct\tAlignment_aa\tEvalue\tStatus")

results = []

for (strand, status), hits in regions.items():

    groups = []

    for hit in sorted(hits):

        if not groups or hit[0] > groups[-1]["end"] + 1000:
            groups.append({"end": hit[1], "hits": [hit]})
        else:
            groups[-1]["hits"].append(hit)
            groups[-1]["end"] = max(groups[-1]["end"], hit[1])

    for group in groups:

        records = group["hits"]

        start = min(r[0] for r in records)
        end = max(r[1] for r in records)
        queries = len({r[2] for r in records})
        best = max(records, key=lambda r: r[6])

        results.append(
            (start, end, strand, queries, len(records), best[3], best[4], best[5], status)
        )

for result in sorted(results):
    print("\t".join(map(str, result)))

# 6. inspect individual hits outside known loci
print("\n===== INDIVIDUAL HITS OUTSIDE KNOWN LOCI =====")
print("Start\tEnd\tStrand\tQuery\tIdentity_pct\tAlignment_aa\tQuery_start\tQuery_end\tQuery_length\tEvalue")

for (strand, status), hits in sorted(regions.items()):

    if status != "Outside_known_loci":
        continue

    for r in sorted(hits):

        print(r[0], r[1], strand, r[2], r[3], r[4], r[7], r[8], r[9], r[5], sep="\t")

# 7. summarize results
print("\n===== SUMMARY =====")
print("Total BLAST HSPs:", total)
print("Total genomic hit groups:", len(results))

for gene in known:
    print("Hit groups overlapping", gene, ":", sum(r[-1] == gene for r in results))

print("Hit groups outside known loci:", sum(r[-1] == "Outside_known_loci" for r in results))

' "${FAMILY}"

done

)
```
For the purpose of this preliminary investigation, nearby BLAST hits within 1 kb of one another were grouped together. Note that these groups do not necessarily correspond to individual gene loci, particularly for SVMPs, whose CDS segments may be separated by relatively long introns.

##### SVMP
The tBLASTn search recovered 170 HSPs distributed across 13 genomic hit groups. Nine of these groups overlapped the known SVMP-1 gene model, whereas four groups occurred outside this annotation.

| Start | End | Strand | Identity (%) | Alignment (aa) | E-value |
|---:|---:|:---:|---:|---:|---:|
| 7464817 | 7465518 | − | 26.606 | 218 | 3.05e-10 |
| 7493006 | 7493548 | + | 28.099 | 121 | 6.53e-07 |
| 16877633 | 16877803 | − | 71.739 | 46 | 1.72e-13 |
| 16879839 | 16879958 | − | 72.500 | 40 | 1.70e-12 |

The first two hits exhibited relatively low sequence similarity to our SVMP queries and were located far away from the known SVMP locus. However, the other two hits were located relatively close to SVMP-1 and exhibited high sequence similarity to *G. ussuriensis* SVMP proteins. These two hits occurred on the same strand and were located near the chromosome boundary.

Interestingly, both hits corresponded to the C-terminal region of *G. ussuriensis* SVMP-20.
| Query | Query start | Query end | Identity (%) | E-value |
|---|---:|---:|---:|---:|
| SVMP-20 | 514 | 553 | 72.500 | 1.70e-12 |
| SVMP-20 | 553 | 598 | 71.739 | 1.72e-13 |

The order of these two alignments was consistent with the negative strand orientation of a potential additional SVMP gene model.

##### PLA2
The tBLASTn search recovered 49 HSPs distributed across six genomic hit groups. Two of these groups corresponded to the two ToxCodAn-Genome PLA2 predictions, whereas four additional groups occurred outside these annotations.

| Start | End | Strand | Identity (%) | Alignment (aa) | E-value |
|---:|---:|:---:|---:|---:|---:|
| 5228152 | 5228289 | − | 45.652 | 46 | 1.30e-06 |
| 7766366 | 7767083 | − | 39.189 | 74 | 4.07e-08 |
| 7771779 | 7772882 | − | 72.500 | 40 | 2.02e-15 |
| 7776311 | 7777615 | + | 72.917 | 48 | 7.17e-19 |
| 7779670 | 7780517 | − | 83.333 | 60 | 1.10e-27 |
| 7784012 | 7784843 | + | 25.781 | 128 | 5.55e-08 |

The identities, alignment lengths, and E-values reported in the tables above correspond to the highest-bitscore HSP within each hit group.

Five of the six PLA2-associated hit groups were located within an approximately 18.5 kb genomic region. This suggests that the chromosome contains additional PLA2 homologs that were not recovered by ToxCodAn-Genome. The most interesting additional candidate was located at 7779670–7780517 bp. Three alignments corresponding to this region collectively covered the entire 119-aa *G. ussuriensis* PLA2-2 query.

| Query start | Query end | Identity (%) | E-value |
|---:|---:|---:|---:|
| 1 | 35 | 97.143 | 1.22e-17 |
| 29 | 74 | 80.435 | 4.07e-19 |
| 60 | 119 | 83.333 | 1.10e-27 |

This provides strong evidence for the presence of a third PLA2 homolog within the same chromosomal cluster. Note, however, that our PLA2-2 query is shorter than the other curated PLA2 proteins. Complete query coverage therefore does not necessarily indicate a complete PLA2 gene model.

#### Reconcile additional G. shedaoensis homologs with general genome annotations
Next, I examined the general genome annotation of *G. shedaoensis* to determine whether the additional SVMP and PLA2 homologs identified by tBLASTn correspond to previously annotated gene models. I also examined the genomic regions surrounding the SVMP and PLA2 clusters for assembly gaps represented by Ns.
```sh
# 0. activate conda env
conda activate funannotate

# 1. directories
PROJECT='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo'
REF="${PROJECT}/synteny/toxin_microsynteny_v2/00_reference"

GENOME="${REF}/G_shedaoensis/genome.fa"
GFF="${REF}/G_shedaoensis/general_annotation.gff3"

# 2. inspect gene models near the svmp chromosome boundary
echo -e "\n===== SVMP REGION ====="

awk -F '\t' '$1 == "GWHBWDU00000013" && $4 <= 16880701 && $5 >= 16852745 && ($3 == "gene" || $3 == "mRNA" || $3 == "CDS" || $3 == "pseudogene")' "${GFF}"

# 3. inspect gene models within the pla2 cluster
echo -e "\n===== PLA2 REGION ====="

awk -F '\t' '$1 == "GWHBWDU00000018" && $4 <= 7790000 && $5 >= 7760000 && ($3 == "gene" || $3 == "mRNA" || $3 == "CDS" || $3 == "pseudogene")' "${GFF}"

# 4. inspect surrounding pla2 genes
echo -e "\n===== PLA2 FLANKING GENES ====="

awk -F '\t' '$1 == "GWHBWDU00000018" && $4 <= 7850000 && $5 >= 7700000 && ($3 == "gene" || $3 == "pseudogene")' "${GFF}" | sort -k4,4n

# 5. inspect assembly gaps
for REGION in GWHBWDU00000013:16852745-16880701 GWHBWDU00000018:7700000-7850000; do

    echo -e "\n===== ${REGION} ====="

    samtools faidx "${GENOME}" "${REGION}" | python -c '

import sys
import re

region = sys.argv[1]
offset = int(region.split(":")[1].split("-")[0]) - 1

seq = "".join(line.strip() for line in sys.stdin if not line.startswith(">")).upper()

print("Region length:", len(seq))
print("N bases:", seq.count("N"))
print("N percentage:", round(100 * seq.count("N") / len(seq), 4) if seq else "NA")

print("Gap_start\tGap_end\tLength")

for match in re.finditer("N+", seq):
    print(offset + match.start() + 1, offset + match.end(), len(match.group()), sep="\t")

' "${REGION}"

done
```

##### SVMP
The two high-identity SVMP hits near the chromosome boundary corresponded to an existing Liftoff gene model, Gshe_Contig7_G00267.

| Attribute | Result |
|---|---|
| Chromosome | GWHBWDU00000013 |
| Start | 16877027 |
| End | 16879975 |
| Strand | − |
| CDS segments | 3 |
| CDS length | 317 bp |
| Valid ORF | False |
| Missing start codon | True |
| Distance from chromosome boundary | 726 bp |

The two tBLASTn hits overlapped two of the three CDS segments of this gene model, providing additional support for its identity as a partial SVMP homolog. One thing to point out here is that this gene model is located only 726 bp from the chromosome boundary. Given its negative strand orientation, the missing N-terminal coding region would be expected toward the end of the assembled chromosome.

While no Ns were detected within the region between SVMP-1 and the chromosome boundary, this does not necessarily mean that the entire SVMP cluster is assembled. Rather, the assembly may have terminated within the SVMP cluster. This interpretation is also consistent with the recovery of additional SVMP gene models on two unplaced scaffolds in our initial ToxCodAn-Genome run.

We cannot establish whether these scaffolds are physical extensions of this chromosome based on the current results. However, it seems likely that the SVMP gene cluster is incompletely resolved in this genome assembly. Therefore, I decided to exclude *G. shedaoensis* from SVMP microsynteny. The partial SVMP gene model will not be classified as a pseudogene, as its incomplete coding sequence may be a consequence of assembly fragmentation rather than biological pseudogenization.

##### PLA2
All three additional homologous regions near the annotated PLA2 genes corresponded to existing Liftoff gene models. Interestingly, while the second ToxCodAn-Genome PLA2 prediction corresponded to an existing Liftoff gene model (Gshe_Contig255_G00047), the first prediction was not represented in the general genome annotation.

The local PLA2-associated gene models can be summarized like so:

| Gene ID | Start | End | Strand | CDS segments |
|---|---:|---:|:---:|---:|
| Gshe_Contig255_G00046 | 7766324 | 7768353 | − | 4 |
| PLA2-1 | 7771779 | 7773153 | − | 4 |
| PLA2-2 / Gshe_Contig255_G00047 | 7776041 | 7777615 | + | 4 |
| Gshe_Contig255_G00048 | 7779670 | 7781071 | − | 4 |
| Gshe_Contig255_G00049 | 7783517 | 7788912 | + | 9 |

All four Liftoff gene models were annotated as having valid ORFs. Furthermore, no Ns were detected within the approximately 150 kb region surrounding the PLA2 cluster (7700000–7850000 bp).

Unlike the SVMP cluster, the PLA2 cluster does not exhibit obvious evidence of truncation or unresolved sequence gaps. This does not necessarily rule out other assembly errors, including collapsed duplications.

#### Validate additional PLA2 gene models in G. shedaoensis
To independently verify the coding sequences of the PLA2-associated Liftoff gene models, I reconstructed their CDS sequences from the genome assembly and translated them into protein sequences.

Run the script below to reconstruct the four gene models. This script will print the reconstructed proteins and their associated ORF assessments without generating any additional files.
```sh
# 0. activate conda env
conda activate funannotate

# 1. directories
PROJECT='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo'
REF="${PROJECT}/synteny/toxin_microsynteny_v2/00_reference"

GENOME="${REF}/G_shedaoensis/genome.fa"
GFF="${REF}/G_shedaoensis/general_annotation.gff3"

# 2. reconstruct cds and translate proteins
python - "${GENOME}" "${GFF}" <<'PY'

import sys
import subprocess
from collections import defaultdict
from Bio.Seq import Seq

genome, gff = sys.argv[1:3]

chrid = "GWHBWDU00000018"

targets = [
    "Gshe_Contig255_G00046.t1",
    "Gshe_Contig255_G00047.t1",
    "Gshe_Contig255_G00048.t1",
    "Gshe_Contig255_G00049.t1"
]

# 3. extract cds coordinates
models = defaultdict(list)

with open(gff) as f:

    for line in f:

        if line.startswith("##FASTA"):
            break

        if line.startswith("#"):
            continue

        r = line.rstrip().split("\t")

        if len(r) != 9 or r[0] != chrid or r[2] != "CDS":
            continue

        attrs = dict(x.split("=", 1) for x in r[8].split(";") if "=" in x)

        for parent in attrs.get("Parent", "").split(","):

            if parent in targets:
                models[parent].append((int(r[3]), int(r[4]), r[6]))

# 4. reconstruct genomic cds
for gene in targets:

    records = sorted(models[gene])

    if not records:
        print("\nMissing gene model:", gene)
        continue

    strands = {r[2] for r in records}

    if len(strands) != 1:
        print("\nInconsistent strand:", gene)
        continue

    strand = records[0][2]
    fragments = []

    for start, end, direction in records:

        fasta = subprocess.check_output(
            ["samtools", "faidx", genome, f"{chrid}:{start}-{end}"],
            text=True
        )

        seq = "".join(x.strip() for x in fasta.splitlines() if not x.startswith(">"))

        fragments.append(seq)

    cds = Seq("".join(fragments).upper())

    if strand == "-":
        cds = cds.reverse_complement()

    # 5. inspect open reading frame
    print("\n=====", gene, "=====")
    print("Strand:", strand)
    print("CDS segments:", len(records))
    print("CDS length:", len(cds))
    print("Start codon:", cds[:3])
    print("Stop codon:", cds[-3:])
    print("Divisible by 3:", len(cds) % 3 == 0)

    if len(cds) % 3 != 0:
        print("WARNING: CDS frame error")
        continue

    protein = str(cds.translate())

    terminal_stop = protein.endswith("*")
    internal_stops = protein[:-1].count("*") if terminal_stop else protein.count("*")

    intact = str(cds[:3]) == "ATG" and terminal_stop and internal_stops == 0

    print("Protein length:", len(protein.rstrip("*")))
    print("Internal stops:", internal_stops)
    print("Terminal stop:", terminal_stop)
    print("Intact ORF:", intact)

    print("\nProtein sequence:")
    print(">" + gene)
    print(protein.rstrip("*"))

PY
```

All four reconstructed gene models contained intact ORFs, consistent with the ORF assessments in the original Liftoff annotation.

| Gene ID (abbreviated) | CDS segments | CDS length | Protein length | Start codon | Stop codon | Internal stops |
|---|---:|---:|---:|---|---|---:|
| G00046 | 4 | 471 | 156 | ATG | TGA | 0 |
| G00047 | 4 | 417 | 138 | ATG | TAA | 0 |
| G00048 | 4 | 438 | 145 | ATG | TGA | 0 |
| G00049 | 9 | 1554 | 517 | ATG | TGA | 0 |

Below are some observations regarding these gene models.

1) Gshe_Contig255_G00046: This gene encodes a 156-aa protein containing several characteristic features of secretory PLA2 proteins. However, its relatively low sequence similarity to our venom PLA2 queries suggests that it may represent a divergent PLA2 family member, potentially a nonvenom homolog. Its identity will be examined during subsequent toxin gene classification.

2) Gshe_Contig255_G00047: The genomic coordinates, strand, and CDS length of this gene model correspond to those of ToxCodAn-Genome PLA2-2. These two annotations will therefore be treated as a single genomic locus.

3) Gshe_Contig255_G00048: This gene encodes a 145-aa protein and exhibits high sequence similarity to our *G. ussuriensis* PLA2 proteins. Its reconstructed coding sequence also contains an intact ORF. We will retain this gene as an additional putative venom PLA2 candidate, pending subsequent classification.

4) Gshe_Contig255_G00049: Unlike the other PLA2-associated gene models, this gene encodes a considerably longer protein (517 aa). While its N-terminal region exhibits characteristics of a secretory PLA2 protein, the remaining sequence is substantially different. This could reflect an incorrectly merged gene model, a genuine gene fusion, or another protein architecture. We will therefore flag this gene for subsequent curation rather than include the entire protein sequence in our PLA2 phylogenetic analysis.

The distant PLA2-associated BLAST hit at approximately 5.23 Mb remains unclassified and will be examined during the standardized homology searches.

So, the preliminary PLA2 inventory for *G. shedaoensis* can be summarized like so:

| Gene ID | Current classification |
|---|---|
| Gshe_Contig255_G00046 | Intact divergent PLA2 homolog |
| PLA2-1 | Intact putative venom PLA2 |
| PLA2-2 / Gshe_Contig255_G00047 | Intact putative venom PLA2 |
| Gshe_Contig255_G00048 | Additional intact putative venom PLA2 |
| Gshe_Contig255_G00049 | PLA2-associated gene model requiring curation |

This gives us three putative venom PLA2 gene candidates, one divergent PLA2 homolog, and one potentially fused gene model within the same chromosomal region.

Unlike the SVMP gene cluster, the PLA2 gene cluster of *G. shedaoensis* appears to be reasonably well resolved. We will retain *G. shedaoensis* for comparative PLA2 microsynteny, subject to identification of conserved flanking genes and final gene model validation.

#### Inspect toxin annotation formats and inventory existing toxin gene models
Before extracting SVMP and PLA2 gene models, we need to determine how each annotation identifies toxin genes. The script below will provide the necessary information to establish an extraction strategy for each species. Since we already examined the toxin gene models of *G. shedaoensis* above, this species is not included in the script below.

```sh
# 0. activate conda env
conda activate funannotate

# 1. directories
REF='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2/00_reference'

cd "${REF}"

# 2. inspect annotation formats
echo -e "\n===== G. USSURIENSIS ====="

cat G_ussuriensis/curated_family_counts.tsv

head -n 5 G_ussuriensis/core_candidates.gtf

grep -m 5 '^>' G_ussuriensis/core_candidates.cds.fasta
grep -m 5 '^>' G_ussuriensis/core_candidates.pep.fasta

echo -e "\n===== C. ADAMANTEUS ====="

head -n 5 C_adamanteus/toxin_annotation.gtf

grep -im 5 'SVMP' C_adamanteus/toxin_annotation.gtf
grep -im 5 'PLA2' C_adamanteus/toxin_annotation.gtf

echo -e "\n===== C. GASPERETTII ====="

head -n 5 C_gasperettii/general_annotation.gff3

grep -im 10 -E 'SVMP|metalloproteinase|ADAM28' C_gasperettii/general_annotation.gff3

grep -im 10 -E 'PLA2|phospholipase' C_gasperettii/general_annotation.gff3

echo -e "\n===== N. NAJA ====="

head -n 5 N_naja/general_annotation.gff3

# 3. inventory toxin gene models
python - <<'PY'

import re
from collections import defaultdict, Counter
from openpyxl import load_workbook

annotations = {
    "G_ussuriensis_core": "G_ussuriensis/core_candidates.gtf",
    "G_ussuriensis_nonredundant": "G_ussuriensis/curated_nonredundant.gtf",
    "C_adamanteus": "C_adamanteus/toxin_annotation.gtf",
    "C_gasperettii": "C_gasperettii/general_annotation.gff3"
}

for species, annotation in annotations.items():

    loci = defaultdict(list)

    with open(annotation) as f:

        for line in f:

            if line.startswith("##FASTA"):
                break

            if line.startswith("#"):
                continue

            r = line.rstrip().split("\t")

            if len(r) != 9 or r[2] != "CDS":
                continue

            if species == "C_gasperettii":

                match = re.search(r'(?:^|;)Parent=([^;]+)', r[8])

                if not match:
                    continue

                for parent in match.group(1).split(","):

                    if re.search(r'(?:^|[-_])(SVMP|PLA2)(?:[-_]|$)', parent, re.I):
                        loci[parent].append(r)

            else:

                match = re.search(r'gene_id\s+"((SVMP|PLA2)-[^"]+)"', r[8])

                if match:
                    loci[match.group(1)].append(r)

    print(f"\n===== {species} =====")
    print("Gene_ID\tChromosome\tStart\tEnd\tStrand\tCDS_segments\tCDS_bp")

    for gene, records in sorted(loci.items()):

        chrom = ",".join(sorted({r[0] for r in records}))
        strand = ",".join(sorted({r[6] for r in records}))

        start = min(int(r[3]) for r in records)
        end = max(int(r[4]) for r in records)

        length = sum(int(r[4]) - int(r[3]) + 1 for r in records)

        print(gene, chrom, start, end, strand, len(records), length, sep="\t")

    if species != "C_gasperettii":
        print("Raw annotation counts:", dict(Counter(g.split("-")[0] for g in loci)))

# 4. inspect N. naja published toxin gene catalog
wb = load_workbook(
    "N_naja/Suryamohan_2020_supplementary_tables.xlsx",
    read_only=True,
    data_only=True
)

print("\n===== N. NAJA: SUPPLEMENTARY TABLE 6B =====")
print("Scaffold\tStart\tEnd\tStrand\tGene_ID\tHomolog\tProtein_length\tORF_status\tProtein_family")

for row in wb["S6b. VG genes"].iter_rows(min_row=5, values_only=True):

    if not row[4]:
        continue

    family = str(row[24] or "")
    homolog = str(row[5] or "")
    text = (family + " " + homolog).lower()

    if any(x in text for x in ["metalloproteinase", "phospholipase a2", "phospholipase a 2", "svmp", "pla2"]):

        values = [row[i] for i in [0, 1, 2, 3, 4, 5, 6, 13, 24]]

        print("\t".join("" if x is None else str(x) for x in values))

print("\n===== N. NAJA: SUPPLEMENTARY TABLE 6C =====")

for row in wb["S6c. VG gene scaffold info"].iter_rows(values_only=True):

    text = " ".join(str(x or "") for x in row).lower()

    if any(x in text for x in ["metalloproteinase", "phospholipase", "svmp", "pla2"]):

        print("\t".join("" if x is None else str(x) for x in row))

wb.close()

PY
```

Below are species-specific observations.

##### G. ussuriensis
Our curated core set contains 17 SVMP candidates and five venom PLA2 candidates. The apparent recovery of an additional PLA2 annotation from the GTF is explained by the inclusion of PLA2-1, which we previously reclassified as PLA2I-like-1. Its original identifier was preserved in the GTF, but this gene should not be included in the venom PLA2 counts.

| Gene ID | CDS length (bp) | Current classification |
|---|---:|---|
| PLA2-1 | 465 | PLA2 inhibitor-like protein |
| PLA2-2 | 357 | Core PLA2 candidate |
| PLA2-3 | 423 | Core PLA2 candidate |
| PLA2-4 | 417 | Disrupted PLA2 gene model |
| PLA2-5 | 417 | Core PLA2 candidate |
| PLA2-6 | 417 | Core PLA2 candidate |
| PLA2-7 | 417 | Core PLA2 candidate |

Note that PLA2-5 and PLA2-6 have identical CDS sequences but are located at distinct genomic loci approximately 10 kb apart. We already decided to retain both annotations in the core set. Also, all five core venom PLA2 candidates and the disrupted PLA2-4 gene model are located on chromosome 16. The PLA2 inhibitor-like gene is located on chromosome 10.

For SVMPs, our curated core set contains 17 candidates located on chromosome 9. The nonredundant annotation contains 19 gene models, including SVMP-16 and SVMP-17, which we previously classified as overlapping predictions representing one unresolved genomic region. Both models were excluded from the core candidate set.

##### C. adamanteus
The published toxin annotation contains 23 SVMP annotations, all of which are located on Cadam_mi-1. The PLA2 family contains five annotated gene models (PLA2-A through PLA2-E), all of which are located on Cadam_mi-8.

| Gene ID | CDS length (bp) |
|---|---:|
| PLA2-A | 417 |
| PLA2-B | 420 |
| PLA2-C | 417 |
| PLA2-D | 375 |
| PLA2-E | 471 |

These five annotations appear to include both venom-associated and nonvenom PLA2 homologs. We will retain all of them for now.

The original SVMP identifiers also contain suffixes that may correspond to differences in protein domain architecture. These will be examined during SVMP classification.

##### C. gasperettii
The curated genome annotation contains 13 SVMP gene models located on CM101933.1. An additional SVMP ancestor-like gene model (rna-SVMP-ancestor-1) is located on a separate chromosome and will be considered separately from the venom SVMP cluster.

The curated venom PLA2 cluster contains two gene models on CM101942.1.

| Gene ID | Start | End | Strand | CDS length (bp) |
|---|---:|---:|:---:|---:|
| rna-CG-PLA2-gD | 7891295 | 7892874 | − | 417 |
| rna-CG-PLA2-gC | 7901523 | 7904795 | + | 441 |

Additional PLA2-related gene models occur on other chromosomes. We will not automatically count these as venom PLA2 genes simply because their annotation identifiers contain PLA2. These additional homologs may nevertheless be useful as reference sequences for differentiating venom-associated PLA2s from other PLA2 family members.

##### N. naja
The published toxin gene catalog contains eight SVMP gene models and two group I venom PLA2 gene models. Six of the eight SVMP gene models were reported as having complete ORFs, whereas two were reported as incomplete, and all eight SVMP gene models occur on ScVE01q_1043;HRSCAF=1199.

The two venom PLA2 gene models (Nana39244 and Nana39246) occur on ScVE01q_344;HRSCAF=411. Additional PLA2 family members were also identified in the published catalog. However, these correspond to other PLA2 groups and should not be directly counted as venom group I PLA2 genes.

One issue we need to resolve here is that the genomic sequence identifiers and gene identifiers in the published toxin catalog differ from those in our locally available NCBI genome annotation.

For example, ScVE01q_344;HRSCAF=411 corresponds to the NCBI sequence SOZL01000342.1 based on the FASTA header. However, the coordinates of the two published venom PLA2 gene models do not directly correspond to the gene models identified in the local general genome annotation.

One important consideration here is that group I and group II PLA2 genes occupy different genomic loci (Bayona-Serrano et al. 2023). Therefore, the two published group I venom PLA2 genes of *N. naja* are outside the scope of our group II PLA2 comparison.

The inclusion of *N. naja* in comparative microsynteny will be evaluated separately for each gene family. Any unresolved coordinate discrepancies will be documented during subsequent gene model reconciliation.

#### Summary of preliminary toxin gene inventories and taxon selection
Based on our preliminary investigation, the initial SVMP and PLA2 inventories can be summarized like so:

| Species | SVMP records | PLA2 records | Annotation source |
|---|---|---|---|
| G. ussuriensis | 17 core candidates | 5 core candidates | Curated core set |
| G. shedaoensis | 1 intact + 1 partial (chromosomal) | 3 provisional candidates | ToxCodAn, Liftoff, and tBLASTn |
| C. adamanteus | 23 | 5 annotated, 3 reported as venom genes | Published toxin annotation |
| C. gasperettii | 13 | 2 | Published curated annotation |
| N. naja | 8 (6 complete + 2 incomplete) | 2 group I genes | Published toxin catalog |

These are preliminary annotation inventories and should not yet be interpreted as directly comparable estimates of complete genomic toxin repertoires.

For *G. ussuriensis*, the table only includes the curated core SVMP and venom PLA2 sets. Disrupted models and other homologs will be considered separately during gene model reconciliation. For *G. shedaoensis*, the additional SVMP annotations on unplaced scaffolds are not included in the chromosomal counts above. Given the apparent incomplete resolution of the SVMP cluster of *G. shedaoensis*, I will use different taxon sets for SVMP and PLA2 microsynteny.

#### Comparative scope

| Reference | Group II PLA2 map | Group II PLA2 tree | SVMP map | SVMP tree |
|---|---|---|---|---|
| *G. ussuriensis* | Main | Main | Main | Main |
| *G. shedaoensis* | Main | Main | Exclude | Main |
| *C. adamanteus* | Main | Main | Main | Main |
| *C. gasperettii* | Main | Main | Main | Main |
| *N. naja* | Conditional | Conditional | Conditional | Main |
| **Planned main set** | **4** | **4** | **3** | **5** |

“Main” identifies a planned comparison subject to quality review. For *N. naja*, the PLA2 tree requires evidence for a group II homolog, and each map requires evidence for the corresponding interval. We will assess these conditional entries independently. We will report the final number of assemblies represented in each panel and the number of sequences in each tree separately.

We will compare entire clusters only where we can establish the corresponding interval and identify flanking genes on both sides. The *G. shedaoensis* SVMP cluster appears incompletely assembled near a chromosome boundary. We will leave its total copy number unresolved and retain reliable individual homologs for phylogenetic review.

#### Decisions carried into Step 2
We can begin the shared inventory while the individual *C. adamanteus* PLA2 assignments and the *N. naja* comparisons remain unresolved. For *G. shedaoensis*, we will keep the divergent PLA2 homolog (G00046) and the potentially merged model (G00049) in separate review categories. Each unresolved decision affects only the relevant record or comparison.

We will distinguish source identifiers, genomic loci and tree tips in the inventory. For each record, we will document map inclusion, tree inclusion and the reason for any exclusion. Once the records for a family have been reviewed, the map and [gene tree](12_ToxinPhylogeny.md) can proceed in parallel.

Our primary objective is to characterize the genomic organization, conservation of microsynteny, and evolutionary relationships of these two gene families. Given that we are comparing individual reference genome assemblies, observed differences in gene copy number and cluster organization will not automatically be interpreted as fixed species-level differences or evidence of evolutionary gene gain or loss. Furthermore, our genomic annotations represent candidate toxin-associated genes whose expression and biological functions have not been experimentally established in *G. ussuriensis*.

### Step 2: Gene model reconciliation

#### C. adamanteus
The primary genome assembly of *C. adamanteus* contains five PLA2 annotations (PLA2-A through PLA2-E) and 23 SVMP annotations. However, Nachtigall et al. (2025) reported three PLA2 and 23 SVMP venom genes in the primary assembly (Table 2).

One important consideration here is that Nachtigall et al. (2025) incorporated relative venom-gland expression and proteomic evidence into their definition of venom genes. Consequently, the number of annotated gene family members may differ from the number of reported venom genes.

We will preserve the original annotation identifiers and distinguish the published venom gene counts from our broader genomic annotation inventory. The individual correspondence between the five PLA2 annotations and the three reported venom genes remains unresolved.

#### G. shedaoensis
##### PLA2
Based on our preliminary assessment in Step 1, the two ToxCodAn-Genome PLA2 predictions and four PLA2-associated Liftoff gene models represent five distinct annotation groups within the same chromosomal region. The apparent discrepancy is explained by PLA2-2 and Gshe_Contig255_G00047 representing the same genomic locus. Our preliminary classification therefore consists of three putative venom PLA2 candidates, one divergent PLA2 homolog, and one potentially merged gene model requiring further curation. The additional distant PLA2-associated hit remains unclassified and is excluded from the preliminary cluster count. We will retain G. shedaoensis for comparative PLA2 microsynteny, subject to confirmation of conserved flanking genes and final gene model assessment.

##### SVMP
The initial ToxCodAn-Genome run using the full genome assembly recovered seven SVMP annotations representing six provisional loci, including annotations on two unplaced scaffolds. In contrast, the chromosome-only run recovered one intact SVMP annotation. Our subsequent assessment of the general genome annotation identified an additional partial SVMP homolog (Gshe_Contig7_G00267) near the chromosome boundary. Given the possibility that the assembled chromosome terminates within the SVMP cluster, we cannot reliably establish the complete SVMP copy number or cluster organization in this assembly. The partial gene model will remain unclassified with respect to pseudogene status. We will therefore exclude G. shedaoensis from comparative SVMP microsynteny while retaining the species for independent phylogenetic assessment.

#### C. gasperettii
##### PLA2
Mochales-Riaño et al. (2025) reported two tandem venom PLA2 genes (PLA2-gD and PLA2-gC) within a genomic region containing the nonvenom PLA2 paralogs PLA2-g2E and PLA2-g2F (Fig. 4C). Our previous examination of the general genome annotation identified four PLA2-associated gene models within the corresponding region.

| Gene ID | Current classification |
|---|---|
| gene-23184 | Putative PLA2G2E homolog |
| CG-PLA2-gD | Published venom PLA2 |
| CG-PLA2-gC | Published venom PLA2 |
| Pla2g2F | PLA2G2F homolog |

The initial microsynteny figure displayed three PLA2 family annotations as candidate venom genes. Subsequent examination of the annotation revealed that the region also contains neighboring PLA2 family members. We will therefore recognize two published venom PLA2 genes in C. gasperettii, consistent with Mochales-Riaño et al. (2025). The remaining PLA2-associated gene models will be distinguished from the published venom gene set.

##### SVMP
The curated genome annotation contains 13 tandem SVMP gene models, consistent with the number reported by Mochales-Riaño et al. (2025)(Fig. 4A). An additional ancestor-like SVMP gene model (rna-SVMP-ancestor-1)
occurs on a separate chromosome and will be considered separately from the venom SVMP cluster.

We will retain C. gasperettii for both PLA2 and SVMP comparative microsynteny and phylogenetic analyses.

#### N. naja

##### PLA2
Suryamohan et al. (2020) reported two group I venom PLA2 genes in the Indian cobra genome. However, the authors also reported group II PLA2 homologs in the same genome (Supplementary Fig. 2c). This distinction is important because our comparative analysis focuses on the genomic organization and evolutionary relationships of group II PLA2 genes. Mochales-Riaño et al. (2025) also included N. naja in their comparative PLA2 microsynteny analysis (Fig. 4C). Our preliminary assessment of the general genome annotation identified the corresponding flanking genes OTUD3 and MUL1, as well as a PLA2G2F homolog. The previously identified coordinate discrepancy involving the
two group I venom PLA2 genes therefore does not directly affect our comparison of the group II PLA2 region.

We will retain N. naja as a conditional comparative reference for group II PLA2 microsynteny and phylogeny. The two published group I venom PLA2 genes will be excluded from both analyses.

##### SVMP
Suryamohan et al. (2020) reported eight clustered SVMP gene models, six of which were annotated as having complete ORFs and two as having incomplete ORFs. Our previous assessment of the general genome annotation also identified six provisional SVMP homologs. Although these counts are consistent, the correspondence between individual gene models in the published toxin catalog and the local genome annotation remains unresolved.

We will retain N. naja for SVMP phylogenetic assessment. Its inclusion in comparative microsynteny will remain conditional on reconciliation of the published and local annotations and confirmation of the corresponding genomic interval. The incomplete gene models will be documented separately.

### Step 3: Standardized comparative assessment

#### Consistency assessment of existing annotations
Before proceeding with comparative analyses, I assessed the consistency between our preliminary microsynteny results (not visible in the repo) and the updated gene model inventories established in Steps 1 and 2. The preliminary microsynteny figures were generated using an earlier version of our annotation and classification workflow. Consequently, some of the previously displayed gene counts differ from our current inventories.

| Species | Previous PLA2 | Current PLA2 | Previous SVMP | Current SVMP |
|---|---:|---|---:|---|
| G. ussuriensis | 6 | 5 core | 19 | 17 core |
| G. shedaoensis | NA | 3 provisional | NA | 1 intact + 1 partial |
| C. adamanteus | 2 | 5 annotated, 3 published | 23 | 23 |
| C. gasperettii | 2 | 2 published | 13 | 13 |
| N. naja | 1 provisional | Group II count unresolved | 6 | 6 complete + 2 incomplete |

For G. ussuriensis, the previous PLA2 figure included the disrupted PLA2-4 gene model. The previous SVMP figure contained 19 annotations, whereas our curated core set contains 17 candidates following the exclusion of two unresolved overlapping predictions. For C. adamanteus, the previous and current assessments differ in their underlying annotation sources and classification criteria. Direct correspondence between the individual records remains unresolved. Throughout the subsequent analyses, we will distinguish original annotation records, nonredundant genomic loci, and curated candidates. Missing or unresolved observations will be recorded explicitly. These preliminary counts should not be interpreted as directly comparable estimates of functional venom gene repertoires.

#### Cross-species assessment of annotation evidence
One important consideration in our comparative analyses is that the available genome assemblies differ in their annotation methods and the types of evidence supporting their toxin gene models. For G. ussuriensis and G. shedaoensis, our assessments primarily rely on genomic annotations, sequence homology, gene model integrity, and genomic context. In contrast, the original genome studies of C. adamanteus, C. gasperettii, and N. naja incorporated additional transcriptomic and/or proteomic evidence into their assessments
of venom genes.

Furthermore, the criteria used to classify venom genes differ among these studies. Direct comparisons of published venom gene counts may therefore reflect differences in annotation and classification methods in addition to biological differences among reference genomes. Given these considerations, we will use genomic loci as the primary unit of comparison for microsynteny analyses. Evidence of venom-gland expression and protein occurrence in venom will be documented separately where available.

We will also distinguish gene model completeness from experimental evidence of venom function. An intact coding sequence alone does not establish venom function, and the absence of expression data does not establish a lack of expression. All comparisons will be interpreted in the context of the individual reference assemblies and their associated annotation limitations.

#### Standardized classification and uncertainty assessment
Given the differences in genome assemblies, annotation pipelines, and supporting evidence among our five species, we will distinguish the following aspects of each gene annotation.

| Category | Description |
|---|---|
| Annotation source | Original annotation pipeline or published gene catalog |
| Gene model status | Intact, partial, disrupted, redundant, or unresolved |
| Genomic context | Resolved, incomplete, or uncertain genomic region |
| Functional evidence | Published experimental evidence, computational prediction, or unresolved |
| Comparative status | Inclusion, exclusion, or pending assessment for each analysis |

These categories will be evaluated independently because a gene model may be structurally complete while its functional classification or genomic context remains uncertain. Partial gene models associated with assembly boundaries will remain unclassified with respect to pseudogene status. Similarly, the absence of a gene annotation within an incompletely resolved genomic region will not be interpreted as evidence of evolutionary gene loss. We will distinguish published venom gene classifications from genomic homology and retain the original annotation identifiers throughout the comparative analyses.

### Step 4: Consolidate the existing annotation records
Let's consolidate the existing annotations for both gene families across all five species. We will use the files already linked under `00_reference` folder under the `synteny/toxin_microsynteny_v2` directory.

The script below will generate a single file under 04_curation named `step4_inventory.tsv`.

There a few important decisions:
- Preserve original annotation identifiers.
- Combine confirmed duplicate annotations.
- Retain distinct tandem copies even when their coding sequences are identical.
- Leave unresolved locus assignments unassigned.
- Maintain separate microsynteny and phylogeny inclusion statuses.

For G. shedaoensis, this initial inventory covers the chromosomal annotations. For N. naja, the published coordinates will remain separate from the local genome annotation pending reconciliation.

```sh
# 0. activate conda env
conda activate funannotate

# 1. construct shared annotation inventory
python - <<'PY'

import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from openpyxl import load_workbook

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2")
ref = root / "00_reference"
out = root / "04_curation" / "step4_inventory.tsv"

U, S, A, C, N = "G_ussuriensis", "G_shedaoensis", "C_adamanteus", "C_gasperettii", "N_naja"
P, V = "PLA2", "SVMP"

gtf, gff = "toxin_annotation.gtf", "general_annotation.gff3"


# 1. Keep one CDS span per gene, preserving GFF3 transcript IDs.
def models(sp, filename):

    parents, parts, aliases = {}, defaultdict(list), defaultdict(set)

    with (ref / sp / filename).open() as fh:

        for line in fh:

            if line.startswith("##FASTA"):
                break

            r = line.rstrip().split("\t")

            if len(r) != 9 or r[2] not in ("CDS", "mRNA", "transcript"):
                continue

            if filename.endswith(".gtf"):

                m = re.search(r'gene_id\s+"((?:PLA2|SVMP)-[^"]+)"', r[8])

                if r[2] != "CDS" or not m:
                    continue

                ids = [m[1]]

                tx = re.search(r'transcript_id\s+"([^"]+)"', r[8])

                if tx and tx[1] != m[1]:
                    aliases[m[1]].add(tx[1])

            else:

                a = dict(x.strip().split("=", 1) for x in r[8].split(";") if "=" in x)

                if "Parent" not in a:
                    continue

                if r[2] != "CDS":
                    parents[a["ID"]] = a["Parent"]
                    continue

                ids = a["Parent"].split(",")

            for key in ids:

                parts[key].append((r[0], int(r[3]), int(r[4]), r[6]))

    grouped = defaultdict(list)

    for key, segments in parts.items():

        gene = parents.get(key, key)

        if sp == S and filename == gff:
            gene = re.sub(r"\.t\d+$", "", gene)

        grouped[gene].extend(segments)

        if key != gene:
            aliases[gene].add(key)

    result = {}

    for gene, seg in grouped.items():

        if sp == S and filename == gff and gene not in shed:
            continue

        if sp == C:

            target = r"(?:rna-)?(?:SVMP-(?:[0-9]+|ancestor-1)|CG-PLA2-g[CD])|gene-23184|(?:rna-|gene-)?Pla2g2F"

            if not any(re.fullmatch(target, x, re.I) for x in [gene, *aliases[gene]]):
                continue

        (chrom, strand), = {(x[0], x[3]) for x in seg}

        span = (chrom, min(x[1] for x in seg), max(x[2] for x in seg), strand)

        result[gene] = (span, "|".join(sorted(aliases[gene])))

    return result


# 2. Assign local locus IDs
rows = []

def add(sp, fam, gene, data, source, role, model="unassessed",
        context="cluster", evidence="prediction", map_use="planned",
        tree_use="planned", assigned=True):

    span, aliases = data

    locus = f"{sp}__{gene}" if assigned else "."

    basis = "published_span" if sp == N else "CDS_span"

    rows.append([
        sp, fam, locus, gene, aliases or ".", source,
        *span, basis, role, model, context, evidence,
        map_use, tree_use
    ])


# 3. G. ussuriensis
core = models(U, "core_candidates.gtf")
nr = models(U, "curated_nonredundant.gtf")

for gene, data in nr.items():

    fam = gene.split("-")[0]

    if gene == "PLA2-1":
        continue

    if gene == "PLA2-4":

        add(U, P, gene, data, "nonredundant", "disrupted",
            "disrupted", map_use="context", tree_use="exclude")

    elif gene in ("SVMP-16", "SVMP-17"):

        add(U, V, gene, data, "nonredundant", "overlap_16_17",
            "unresolved", "uncertain", map_use="pending",
            tree_use="exclude", assigned=False)

    elif gene in core:

        add(U, fam, gene, data, "core+nonredundant", "core")

    else:

        raise ValueError(f"Unclassified nonredundant ID: {gene}")


# 4. G. shedaoensis
shed = {
    "Gshe_Contig255_G00046": "divergent",
    "Gshe_Contig255_G00047": "alias",
    "Gshe_Contig255_G00048": "provisional",
    "Gshe_Contig255_G00049": "possible_merge",
    "Gshe_Contig7_G00267": "boundary_partial"
}

tc, lift = models(S, gtf), models(S, gff)

for gene, role in shed.items():

    span, tx = lift[gene]

    if role == "alias":

        if span != tc["PLA2-2"][0]:
            raise ValueError("PLA2-2 and G00047 have different spans. Review before merging.")

        other = "|".join(filter(None, [gene, tx, tc["PLA2-2"][1]]))

        add(S, P, "PLA2-2", (span, other), "ToxCodAn+Liftoff",
            "provisional", "intact")

    elif role == "boundary_partial":

        add(S, V, gene, lift[gene], "Liftoff", role, "partial",
            "incomplete", map_use="exclude", tree_use="pending")

    elif role == "possible_merge":

        add(S, P, gene, lift[gene], "Liftoff", role, "unresolved",
            map_use="pending", tree_use="pending", assigned=False)

    elif role == "divergent":

        add(S, P, gene, lift[gene], "Liftoff", role, "intact",
            map_use="context", tree_use="pending")

    else:

        add(S, P, gene, lift[gene], "Liftoff", role, "intact")

add(S, P, "PLA2-1", tc["PLA2-1"], "ToxCodAn",
    "provisional", "intact")

add(S, V, "SVMP-1", tc["SVMP-1"], "ToxCodAn",
    "chromosomal", "intact", "incomplete", map_use="exclude")


# 5. C. adamanteus and C. gasperettii
for gene, data in models(A, gtf).items():

    fam = gene.split("-")[0]

    add(A, fam, gene, data, "Nachtigall_2025_primary", "annotated",
        evidence="unresolved" if fam == P else "published_class")


for gene, data in models(C, gff).items():

    ids = (gene + "|" + data[1]).lower()

    src = "Mochales_Riano_2025"

    if "svmp-ancestor" in ids:

        add(C, V, gene, data, src, "ancestor_like",
            context="outside_cluster", map_use="exclude",
            tree_use="pending")

    elif "svmp-" in ids or "cg-pla2-" in ids:

        add(C, V if "svmp-" in ids else P, gene, data, src,
            "published", evidence="published_class")

    else:

        add(C, P, gene, data, src, "neighbor",
            map_use="context", tree_use="pending")


# 6. N. naja published annotation catalog
wb = load_workbook(
    ref / N / "Suryamohan_2020_supplementary_tables.xlsx",
    read_only=True,
    data_only=True
)

for r in wb["S6b. VG genes"].iter_rows(min_row=5, max_col=25, values_only=True):

    if not r[4] or r[4] in ("Nana39244", "Nana39246"):
        continue

    family = str(r[24]).lower()

    status = str(r[13] or "unassessed").strip().lower()

    if "venom metalloproteinase" in family:

        fam, role = V, "catalog_" + status

    elif "phospholipase a2" in family and re.search(r"\bpla2g2(?!\d)|\bgroup\s+II[A-H]?\b", str(r[5]), re.I):

        fam, role = P, "group_II_label"

    else:
        continue

    span = (r[0], int(r[1]), int(r[2]), r[3])

    add(N, fam, r[4], (span, ""), "Suryamohan_2020_S6b",
        role, status, "catalog_only", "unresolved",
        "pending", "pending", False)

wb.close()


# 7. Export inventory
order = [U, S, A, C, N]

rows.sort(key=lambda x: (order.index(x[0]), x[1], x[6], x[7], x[3]))

header = "species family locus_id source_id other_ids source seqid start end strand coord_basis role model_status genomic_context functional_evidence map_status tree_status"

out.parent.mkdir(parents=True, exist_ok=True)

with out.open("w", newline="") as fh:

    writer = csv.writer(fh, delimiter="\t", lineterminator="\n")

    writer.writerow(header.split())

    writer.writerows(rows)


# 8. Print summary
print("Species\tFamily\tRows\tBreakdown")

for sp in order:

    for fam in (P, V):

        counts = Counter(r[11] for r in rows if r[:2] == [sp, fam])

        print(sp, fam, sum(counts.values()),
              ", ".join(f"{k}={v}" for k, v in counts.items()) or "NO RECORDS",
              sep="\t")

print(out)

PY
```

The output will show that all ten species–family combinations match our expectations, totaling 89 inventory entries.

#### Reconcile C. adamanteus annotations
For this species, the discrepancies primarily arise from differences in venom gene classification criteria and haplotype-specific structural variation.
| Gene family | GTF annotations | Published venom genes | Source of discrepancy |
|---|---:|---:|---|
| PLA2 | 5 | 3 | Functional classification criteria |
| SVMP | 23 | 23 | No discrepancy in primary assembly |

- __PLA2:__ Nachtigall et al. (2025) incorporated venom-gland expression, proteomic evidence, and previous literature into their classification criteria. Only PLA2-A, PLA2-B, and PLA2-C were classified as venom genes. PLA2-D and PLA2-E remain additional genomic homologs with unresolved functional classifications.
- __Differences between studies:__ Hogan et al. (2024) detected PLA2-B but did not classify it as a toxin, explaining the difference between the previously reported two and currently recognized three venom PLA2 genes.
- __SVMP:__ All 23 primary assembly annotations agree with the published inventory. Haplotype 1 contains only 17 SVMP genes because of a six-gene deletion, whereas haplotype 2 contains all 23. See supplementary data from [Nachtigall et al. (2025)](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/mbe/42/4/10.1093_molbev_msaf058/2/msaf058_supplementary_data.pdf?Expires=2147483647&Signature=byg-Yi0RqJ63AIhDTwlIWoeuMSXap1vC834GIyHwmYeGYpinx1oTNdvbJhNYLqF5JycTLwCvqCQnKZgPI7CK0QSCcA0w6sHLQzG95lWjvSjPswk9DAKk4qOx0qZFOH4DfPVHAxr~YJPs~Sg0N-zJ3aU9x~csvBgAxy4RSub4CkqqGnzfXnWpsJe-UYPc~MRqeb2aSD8yFQFKZcje2h~6XyAhZze~yXpsdbmEbN6BKmk-N15aIMdkFN8yzfKEYxpiszw6hW-KvjWsQXSshnHcQmYunPXzTnombPfRFMlG4ep5onRl-1KoHHZ83sNGczRgFT7MlfeDhgNVH52D1r7alw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA)

The supplementary file accompanying Nachtigall et al. (2025) clarifies the genomic spans of C. adamanteus PLA2 and SVMP annotations:
| Gene family | Chromosome | GTF annotations | Published venom genes | Haplotype 1 | Haplotype 2 |
|---|---|---:|---:|---:|---:|
| PLA2 | Cadam_mi-8 | 5 | 3 | 3 | 3 |
| SVMP | Cadam_mi-1 | 23 | 23 | 17 | 23 |

#### Reconcile the N. naja annotations
For this species, the discrepancies primarily arise from differences in gene family classification, annotation completeness, and genomic sequence identifiers.
| Gene family | Published inventory | Local inventory | Source of discrepancy |
|---|---|---|---|
| PLA2 | 2 group I venom genes; 3 group II-labeled homologs | 1 provisional group II homolog | Different PLA2 groups and unresolved annotation correspondence |
| SVMP | 8 gene models | 6 provisional homologs | Two published models have incomplete ORFs |

- __PLA2:__ Suryamohan et al. (2020) reported two group I venom PLA2 genes. Our comparative analysis focuses on group II PLA2 homologs, which occupy a separate genomic region. Three group II-labeled records occur in their supplementary catalog.
- __SVMP:__ Six of the eight published models have complete ORFs, potentially explaining the recovery of six local homologs. Individual correspondence remains unconfirmed.
- __Sequence identifiers:__ The published catalog uses original scaffold identifiers, whereas our local annotation uses GenBank accessions. We have resolved the chromosome naming correspondence through the assembly report.

Examining the published scaffold identifiers and the GenBank chromosome accessions in the official Nana_v5 assembly report resolves the scaffold naming discrepancy. We can now compare the published gene coordinates directly with the local GFF3 annotations. 
| Family | Published scaffold | GenBank accession | Chromosome |
|---|---|---|---|
| Group II PLA2 | ScVE01q_221;HRSCAF=275 | CM019158.1 | MIC_11 |
| SVMP | ScVE01q_1043;HRSCAF=1199 | CM019156.1 | MIC_1 |

The following script calculates reciprocal coordinate overlap between the 11 published N. naja records and locally annotated gene models. It preserves the existing inventory.
```sh
# 0. activate conda env
conda activate funannotate

# 1. reconcile published and local annotations
python - <<'PY'

import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

# 1. directories
root = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2")

work = root / "04_curation"
gff = root / "00_reference/N_naja/general_annotation.gff3"
out = work / "step4_naja_overlap.tsv"


# 2. chromosome correspondence from Nana_v5 assembly report
aliases = {
    "ScVE01q_221;HRSCAF=275": "CM019158.1",
    "ScVE01q_1043;HRSCAF=1199": "CM019156.1"
}


# 3. read published annotation inventory
with (work / "step4_inventory.tsv").open() as fh:

    records = [
        r for r in csv.DictReader(fh, delimiter="\t")
        if r["species"] == "N_naja"
    ]

if not records:
    sys.exit("No N_naja records found in step4_inventory.tsv")


# 4. read locally annotated gene models
genes = defaultdict(list)

with gff.open() as fh:

    for line in fh:

        if line.startswith("##FASTA"):
            break

        f = line.rstrip().split("\t")

        if len(f) != 9 or f[0] not in aliases.values() or f[2] not in ("gene", "pseudogene"):
            continue

        attrs = dict(x.strip().split("=", 1) for x in f[8].split(";") if "=" in x)

        genes[f[0]].append((attrs["ID"], f[2], int(f[3]), int(f[4]), f[6]))


# 5. calculate coordinate overlaps
pairs = []
uses = Counter()

for r in records:

    chrom = aliases[r["seqid"]]

    if not genes[chrom]:
        sys.exit(f"No gene features on {chrom}. Check the GFF3 sequence IDs.")

    a, b = int(r["start"]), int(r["end"])

    hits = []

    for gid, kind, x, y, strand in genes[chrom]:

        bp = min(b, y) - max(a, x) + 1

        if bp > 0:

            hits.append((gid, kind, x, y, strand, bp))

            uses[chrom, gid] += 1

    pairs.append((r, chrom, a, b, hits))


# 6. export and summarize results
header = "family catalog_id catalog_status catalog_seqid accession start end strand local_id type local_start local_end local_strand overlap_bp catalog_pct local_pct local_hits catalog_hits"

print("Family\tCatalog\tLocal\tStrands\tCat%\tLocal%\tLocal_hits\tCatalog_hits")

with out.open("w", newline="") as fh:

    w = csv.writer(fh, delimiter="\t", lineterminator="\n")

    w.writerow(header.split())

    for r, chrom, a, b, hits in pairs:

        base = [
            r["family"], r["source_id"], r["model_status"],
            r["seqid"], chrom, a, b, r["strand"]
        ]

        for gid, kind, x, y, strand, bp in hits or [(".", ".", ".", ".", ".", 0)]:

            pc = round(100 * bp / (b - a + 1), 2)

            pg = round(100 * bp / (y - x + 1), 2) if bp else "."

            n = uses[chrom, gid] if bp else 0

            w.writerow(base + [gid, kind, x, y, strand, bp, pc, pg, len(hits), n])

            print(
                r["family"], r["source_id"], gid,
                r["strand"] + "/" + strand,
                pc, pg, len(hits), n, sep="\t"
            )

print(out)

PY
```

The output should look like this:
| Family | Published ID | NCBI gene ID | ORF status | Strand | Catalog overlap (%) | NCBI overlap (%) |
|---|---|---|---|:---:|---:|---:|
| PLA2 | Nana37624 | gene-E2320_006364 | Complete | − | 100 | 100 |
| PLA2 | Nana37625 | gene-E2320_006365 | Complete | − | 100 | 100 |
| PLA2 | Nana37627 | gene-E2320_006357 | Complete | + | 100 | 99.75 |
| SVMP | Nana28324 | — | Complete | + | 0 | — |
| SVMP | Nana28325 | gene-E2320_006949 | Complete | + | 100 | 100 |
| SVMP | Nana28326 | gene-E2320_006954 | Complete | + | 100 | 100 |
| SVMP | Nana28327 | gene-E2320_006952 | Complete | + | 100 | 100 |
| SVMP | Nana28328 | gene-E2320_006953 | Complete | + | 100 | 100 |
| SVMP | Nana28329 | gene-E2320_006956 | Incomplete | + | 100 | 100 |
| SVMP | Nana28332 | gene-E2320_006957 | Complete | + | 100 | 100 |
| SVMP | Nana28334 | gene-E2320_006955 | Incomplete | + | 100 | 100 |

Nana28324 appears to be an annotation discrepancy between the published toxin catalog and the NCBI general genome annotation. This could be due to omission from the general genome annotation, or differences between manually curated and deposited annotations. We will retain Nana28324 in the inventory.

#### Update the `step4_inventory.tsv` file
We have resolved the annotation discrepancies for C. adamanteus and N. naja, but these decisions have yet to be incorporated into `step4_inventory.tsv`.

The script below incorporates our reconciliation decisions into the shared annotation inventory. It takes `step4_inventory.tsv` and `step4_naja_overlap.tsv` as inputs:
```sh
# 0. activate conda env
conda activate funannotate

# 1. update shared annotation inventory
python - <<'PY'

import csv
from collections import defaultdict
from pathlib import Path

d = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2/04_curation")

out = d / "step4_inventory_reconciled.tsv"


# 1. read existing tables
def read_tsv(name):

    with (d / name).open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


rows = read_tsv("step4_inventory.tsv")

hits = defaultdict(list)

for h in read_tsv("step4_naja_overlap.tsv"):

    if h["local_id"] == "." or h["strand"] == h["local_strand"]:

        hits[h["catalog_id"]].append(h)


# 2. reconcile annotation records
extra = "accession local_id local_start local_end local_strand catalog_pct local_pct".split()

for r in rows:

    gene = r["source_id"]

    r.update(dict.fromkeys(extra, "."))


    # C. adamanteus
    if r["species"] == "C_adamanteus":

        if gene in ("PLA2-D", "PLA2-E"):

            r.update(role="additional_homolog",
                     functional_evidence="unresolved")

        elif gene in ("PLA2-A", "PLA2-B", "PLA2-C") or r["family"] == "SVMP":

            r.update(role="published",
                     functional_evidence="published_class")


    # N. naja
    elif r["species"] == "N_naja":

        if len(hits[gene]) != 1:
            raise ValueError(f"{gene}: expected one reviewed overlap row")

        h = hits[gene][0]

        r.update({key: h[key] for key in extra})

        if h["local_id"] == ".":

            r.update(map_status="context",
                     tree_status="pending")

            continue

        r.update(locus_id="N_naja__" + h["local_id"],
                 genomic_context="matched_span",
                 map_status="planned")

        if r["family"] == "SVMP":

            r["tree_status"] = {
                "complete": "planned",
                "incomplete": "exclude"
            }[r["model_status"]]


# 3. export updated inventory
with out.open("w", newline="") as f:

    writer = csv.DictWriter(f, fieldnames=list(rows[0]),
                            delimiter="\t", lineterminator="\n")

    writer.writeheader()
    writer.writerows(rows)


# 4. summarize
print("Inventory rows:", len(rows))
print("Assigned locus IDs:", sum(r["locus_id"] != "." for r in rows))
print("Unassigned:", ", ".join(r["source_id"] for r in rows if r["locus_id"] == "."))
print(out)

PY
```

The output will print this out: 
```sh
Unassigned: SVMP-16, SVMP-17, Gshe_Contig255_G00049, Nana28324
```
...which can be broken down further like so:
| Species | Record | Reason |
|---|---|---|
| *G. ussuriensis* | SVMP-16, SVMP-17 | Overlapping gene models |
| *G. shedaoensis* | Gshe_Contig255_G00049 | Potentially merged gene model |
| *N. naja* | Nana28324 | Published annotation without an overlapping NCBI gene model |

### Step 5: Comparative assessment of gene models and genomic context
Now, our objective is to determine whether the PLA2 and SVMP regions occupy corresponding genomic intervals across the comparison species. There are nine regions we are going to examine.
| Species | PLA2 | SVMP |
|---|:---:|:---:|
| *G. ussuriensis* | V | V |
| *G. shedaoensis* | V | Excluded |
| *C. adamanteus* | V | V |
| *C. gasperettii* | V | V |
| *N. naja* | V | V |

The script below will:
1. Read step4_inventory_reconciled.tsv.
2. Determine provisional boundaries for each genomic region.
3. Retrieve the five nearest annotated genes on either side.
4. Identify gene names shared across species, allowing for reversed chromosome orientations.

```sh
# 0. activate conda env
conda activate funannotate

# 1. retrieve and compare flanking genes
python - <<'PY'

import csv
import sys
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

root = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2")

src = root / "04_curation/step4_inventory_reconciled.tsv"
out = root / "05_classification/step5_1_flanks.tsv"


# 1. determine provisional genomic intervals
regions = defaultdict(lambda: defaultdict(list))

with src.open(newline="") as f:

    for r in csv.DictReader(f, delimiter="\t"):

        if r["map_status"] == "exclude":
            continue

        chrom = r["accession"] if r["accession"] not in ("", ".") else r["seqid"]

        span = regions[r["species"]][r["family"], chrom]

        span.extend([int(r["start"]), int(r["end"])])

        if r["local_id"] not in ("", "."):

            span.extend([int(r["local_start"]), int(r["local_end"])])


# 2. retrieve general genome annotations
flanks = {}
seen = defaultdict(set)

for sp, intervals in regions.items():

    genes = {chrom: [] for fam, chrom in intervals}
    products = {}

    with (root / "00_reference" / sp / "general_annotation.gff3").open() as f:

        for line in f:

            if line.startswith("##FASTA"):
                break

            t = line.rstrip().split("\t")

            if len(t) != 9 or t[0] not in genes or t[2] not in ("gene", "mRNA", "transcript"):
                continue

            a = dict(x.strip().split("=", 1) for x in t[8].split(";") if "=" in x)

            if t[2] == "gene":

                gid = unquote(a["ID"])

                name = unquote(a.get("gene") or a.get("gene_name") or a.get("Name") or "")

                if name in (gid, a.get("locus_tag")) or name.lower() in (".", "-", "unknown", "hypothetical protein", "uncharacterized protein"):
                    name = ""

                genes[t[0]].append((int(t[3]), int(t[4]), gid, name, t[6]))

            if a.get("product"):

                ids = a["ID"] if t[2] == "gene" else a.get("Parent", "")

                for key in ids.split(","):

                    products.setdefault(unquote(key), unquote(a["product"]))


    # 3. retrieve five neighboring genes on each side
    for (fam, chrom), span in intervals.items():

        lo, hi = min(span), max(span)

        if not genes[chrom]:
            raise ValueError(f"No gene features for {sp} on {chrom}")

        left = sorted((lo - g[1] - 1, g) for g in genes[chrom] if g[1] < lo)

        right = sorted((g[0] - hi - 1, g) for g in genes[chrom] if g[0] > hi)

        for side, hits in (("left", left), ("right", right)):

            group = flanks[sp, fam, chrom, lo, hi, side] = []

            for gap, (start, end, gid, name, strand) in hits[:5]:

                group.append((gap, gid, name, products.get(gid, ""), start, end, strand))

                if name:

                    seen[fam, name.casefold()].add(sp)


# 4. compare neighboring gene names across species
out.parent.mkdir(parents=True, exist_ok=True)

print("Species\tFamily\tChromosome\tSide\tCandidates (nearest first)")

with out.open("w", newline="") as f:

    w = csv.writer(f, delimiter="\t", lineterminator="\n")

    w.writerow("species family seqid region_start region_end side rank gap_bp gene_id name product start end strand shared_with".split())

    for key, group in flanks.items():

        sp, fam, chrom, lo, hi, side = key

        labels = []

        for rank, (gap, gid, name, product, start, end, strand) in enumerate(group, 1):

            others = sorted(seen[fam, name.casefold()] - {sp}) if name else []

            labels.append((name or product or gid) + ("*" if others else ""))

            w.writerow([*key, rank, gap, gid, name or ".", product or ".", start, end, strand, "|".join(others) or "."])

        print(sp, fam, chrom, side, " | ".join(labels) or "none", sep="\t")

print(out)

PY
```
The output can be summarized like so:
| Species | Family | Chromosome | Left flanking genes (nearest first) | Right flanking genes (nearest first) |
|---|---|---|---|---|
| *G. ussuriensis* | PLA2 | G_ussuri_chr16 | **PLA2G2F, MUL1**, CAMK2N2_2, VWA5B1_3, VWA5B1_2 | PLA2G2E_6, **OTUD3, YBX1**, HP, CCDC30 |
| *G. shedaoensis* | PLA2 | GWHBWDU00000018 | G00045, G00044, G00043, G00042, G00041 | G00050, G00051, G00052, G00053, G00054 |
| *C. adamanteus* | PLA2 | Cadam_mi-8 | **OTUD3**, HP, **YBX1**, HP, CCDC30_2 | **PLA2G2F, MUL1**, DDX19B, HP × 2 |
| *C. gasperettii* | PLA2 | CM101942.1 | **OTUD3**, Nuclease-sensitive element-binding protein 1, HP, PPIH, HP | **MUL1**, VWFA5B1, RNA helicase, UBXN10, FAM43B |
| *N. naja* | PLA2 | CM019158.1 | Putative peptidyl-prolyl cis-trans isomerase, HP, putative phosphopantothenate cysteine ligase, HP, putative solute carrier family 2 | Putative ubiquitin ligase activator of NFKB 1-like protein, HP, putative DDX19B, putative UBX domain-containing protein, HP |
| *G. ussuriensis* | SVMP | G_ussuri_chr9 | **STC1, NKX3-1**, HP, FUN_014510, ENTPD4 | HP × 2, **DOCK5**, HP, **GNRH1** |
| *C. adamanteus* | SVMP | Cadam_mi-1 | HP × 3, **DOCK5**, HP | ADAM28_27, **STC1, NKX3-1**, HP × 2 |
| *C. gasperettii* | SVMP | CM101933.1 | IF rod domain-containing protein, Neurofilament light, **DOCK5, GNRH1**, KCTD9 | Uncharacterized protein, **STC1, NKX3-1**, HP, SLC25A37 |
| *N. naja* | SVMP | CM019156.1 | HP, putative metalloprotein, HP × 3 | HP × 5 |

Both gene families exhibit reversed anchor order in G. ussuriensis relative to C. adamanteus and C. gasperettii. The result also suggests that PLA2 anchor for G. shedaoensis and SVMP anchor for N. naja remain unresolved, with Naja PLA2 anchor only partially resolved.

#### Identify and assess conserved flanking genes
For G. shedaoensis and Naja, the script below will identify candidate conserved flanking genes using the orthogroups already generated during our `GENESPACE` chromosomal macrosynteny analysis. Note that G. ussuriensis is used as a reference species. This allows us to identify genes even when their functional annotations are missing or uninformative. The script reads `step5_1_flanks.tsv` (which was generated by running the script above) and retrieves the gene identifiers corresponding to our selected markers in G. ussuriensis. 

These selected markers are:
| Family | Primary markers | Supporting markers |
|---|---|---|
| PLA2 | MUL1, OTUD3 | YBX1 |
| SVMP | STC1, DOCK5 | NKX3-1, GNRH1 |

```sh
# 0. activate conda env
conda activate funannotate

# 1. identify conserved flanking genes using globOG
python - <<'PY'

import csv
from collections import defaultdict
from pathlib import Path

syn = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny")

gs = syn / "GENESPACE"
d = syn / "toxin_microsynteny_v2/05_classification"

out = d / "step5_1_anchor_globOG.tsv"


# 1. define reference and comparison species
ref = "Gloydius_ussuriensis"

targets = {
    "G_shedaoensis": "Gloydius_shedaoensis",
    "N_naja": "Naja_naja"
}

markers = {
    "PLA2": ["MUL1", "OTUD3", "YBX1"],
    "SVMP": ["STC1", "DOCK5", "NKX3-1", "GNRH1"]
}


def read(path):

    with path.open(newline="") as f:

        yield from csv.DictReader(f, delimiter="\t")


# 2. retrieve reference IDs and genomic intervals
ids, regions, ranks = {}, {}, {}

for r in read(d / "step5_1_flanks.tsv"):

    sp, fam = r["species"], r["family"]

    if sp == "G_ussuriensis":

        name = r["name"] if r["name"] != "." else r["product"]

        if name in markers[fam]:

            ids[fam, name] = r["gene_id"]

    elif sp in targets:

        regions[sp, fam] = r["seqid"], int(r["region_start"]), int(r["region_end"])

        ranks[sp, fam, r["gene_id"]] = r["rank"]


# 3. retrieve standard orthogroup assignments
groups = {}
has_groups = set()

members = defaultdict(set)

genomes = {ref, *targets.values()}

for r in read(gs / "results/combBed.txt"):

    genome, gid, og = r["genome"], r["id"], r["globOG"]

    if genome in genomes and og.startswith("OG"):

        has_groups.add(genome)

        members[genome, og].add(gid)

        if genome == ref:

            groups[gid] = og


# 4. determine positions of corresponding orthogroup members
with out.open("w", newline="") as f:

    w = csv.writer(f, delimiter="\t", lineterminator="\n")

    header = "species family marker globOG ref_n target_n candidate_id seqid position gap_bp rank".split()

    w.writerow(header)

    print(*header, sep="\t")

    for sp, genome in targets.items():

        if genome not in has_groups:

            print(genome, "has no usable globOG rows. Skipping.")

            continue

        loci = {r["locus_id"]: r for r in read(gs / "mapping" / (genome + ".longest_isoform.tsv"))}

        for fam, names in markers.items():

            if (sp, fam) not in regions:
                continue

            chrom, lo, hi = regions[sp, fam]

            for name in names:

                og = groups[ids[fam, name]]

                hits = sorted(members[genome, og])

                for gid in hits or ["."]:

                    seq = gap = "."

                    pos = "no_member" if not hits else "no_coordinates"

                    if hits and gid in loci:

                        m = loci[gid]

                        seq = m["source_chromosome"]

                        a, b = int(m["start"]), int(m["end"])

                        if seq != chrom:

                            pos = "other_chromosome"

                        elif b < lo:

                            pos, gap = "left", lo - b - 1

                        elif a > hi:

                            pos, gap = "right", a - hi - 1

                        else:

                            pos, gap = "overlap", 0

                    row = [sp, fam, name, og, len(members[ref, og]), len(hits), gid, seq, pos, gap, ranks.get((sp, fam, gid), ".")]

                    w.writerow(row)

                    print(*row, sep="\t")

print(out)

PY
```
The output will look like this:
| Species | Family | Marker | Orthogroup | Ref. copies | Target copies | Candidate gene ID | Chromosome | Position | Distance (bp) | Rank |
|---|---|---|---|---:|---:|---|---|---|---:|---:|
| *G. shedaoensis* | PLA2 | MUL1 | OG0015286 | 1 | 1 | Gshe_Contig255_G00049 | GWHBWDU00000018 | Overlap | 0 | — |
| *G. shedaoensis* | PLA2 | OTUD3 | OG0011234 | 1 | 1 | Gshe_Contig255_G00045 | GWHBWDU00000018 | Left | 959 | 1 |
| *G. shedaoensis* | PLA2 | YBX1 | OG0011722 | 1 | 1 | Gshe_Contig255_G00044 | GWHBWDU00000018 | Left | 10,012 | 2 |
| *N. naja* | PLA2 | MUL1 | OG0015286 | 1 | 1 | gene-E2320_006356 | CM019158.1 | Right | 847 | 1 |
| *N. naja* | PLA2 | OTUD3 | OG0011234 | 1 | 1 | gene-E2320_006360 | CM019158.1 | Overlap | 0 | — |
| *N. naja* | PLA2 | YBX1 | OG0011722 | 1 | 0 | — | — | No member | — | — |
| *N. naja* | SVMP | STC1 | OG0010140 | 1 | 1 | gene-E2320_006948 | CM019156.1 | Left | 234,455 | 3 |
| *N. naja* | SVMP | DOCK5 | OG0010142 | 1 | 1 | gene-E2320_006961 | CM019156.1 | Right | 267,954 | 3 |
| *N. naja* | SVMP | NKX3-1 | OG0013375 | 1 | 1 | gene-E2320_006947 | CM019156.1 | Left | 321,050 | 4 |
| *N. naja* | SVMP | GNRH1 | OG0015722 | 1 | 0 | — | — | No member | — | — |

Therefore, for G. shedaoensis PLA2, all three markers have single-copy orthogroup membership in both species. OTUD3 and YBX1 occur consecutively on the left side of the PLA2 region, providing strong support for conserved genomic organization. The most important finding is the assignment of Gshe_Contig255_G00049 to the MUL1 orthogroup. 

For N. naja PLA2, both primary anchors were recovered. MUL1 occurs immediately to the right of the provisional interval, OTUD3 overlaps the provisional interval, and YBX1 has no corresponding orthogroup member. For SVMP, both primary anchors occur on opposite sides of the provisional SVMP interval. STC1 occurs approximately 234 kb to the left, DOCK5 occurs approximately 268 kb to the right, and NKX3-1 provides additional support on the left.

#### Assess gene model completeness and annotation consistency across species
The script below will assess gene model completeness and structural consistency across the five species using existing annotation records and previous assessment results. It takes `step4_inventory_reconciled.tsv` as its starting point and evaluates all 89 inventory records. 

The script uses different sources of evidence depending on the species.
| Species | Input | Assessment |
|---|---|---|
| *G. ussuriensis* | `final_gene_integrity_check.tsv` | Reuses Document 9 curation and integrity checks |
| *G. shedaoensis* | Step 4 inventory | Retains Step 1 assessment results |
| *C. adamanteus* | `toxin_annotation.gtf` | Performs new structural consistency checks |
| *C. gasperettii* | `general_annotation.gff3` | Performs new structural consistency checks |
| *N. naja* | Step 4 inventory | Retains published ORF completeness classifications |

For C. adamanteus and C. gasperettii, the script examines the following characteristics.
| Check | Purpose |
|---|---|
| Transcript count | Identify genes with multiple annotated coding transcripts |
| CDS segment count | Determine the number of coding segments |
| CDS length | Calculate the combined length of coding segments |
| Chromosome consistency | Verify agreement with the shared inventory |
| Strand consistency | Verify consistent transcriptional orientation |
| Coordinate consistency | Verify agreement between CDS boundaries and inventory coordinates |
| CDS overlap | Identify unexpected overlaps between coding segments |
| CDS phase consistency | Assess reading-frame continuity across segments where phase information is available |
| Partial annotation flags | Identify explicitly incomplete annotations |
| Start and stop codon features | Determine whether coding boundaries are explicitly annotated |

Based on these results, the script assigns an assessment status to each record. For example:
| Classification | Interpretation |
|---|---|
| `curated_consistent` | Consistent with previous curation and integrity checks |
| `intact` | Previously assessed as intact |
| `ends_unverified` | Coding boundaries could not be confirmed from annotation features |
| `disrupted` | Previously identified disrupted model |
| `partial` | Previously identified incomplete model |
| `unresolved` | Existing annotation uncertainty |
| `review` | Requires individual assessment |

This script primarily evaluates annotation-level structural consistency. It does not extract genomic sequences, independently translate coding sequences, or experimentally validate gene function.

```sh
# 0. activate conda env
conda activate funannotate

# 1. assess existing gene models
python - <<'PY'

import csv, re, sys
from collections import Counter, defaultdict
from pathlib import Path

project = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo")

root = project / "synteny/toxin_microsynteny_v2"

audit = project / "annotation/toxin_gene_annotation_RNAdata_added/SRR35908235_ToxCodAn-Genome/all120_QC/curation/exports/final_gene_integrity_check.tsv"

out = root / "05_classification/step5_2_model_assessment.tsv"


# 1. read existing inventory and curation results
def read(path):

    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


rows = read(root / "04_curation/step4_inventory_reconciled.tsv")

qc = {q["Original_ID"]: q for q in read(audit)}

files = {
    "C_adamanteus": "toxin_annotation.gtf",
    "C_gasperettii": "general_annotation.gff3"
}


# 2. retrieve annotation features
models = defaultdict(lambda: defaultdict(set))
ends = defaultdict(set)
flags = defaultdict(set)

for sp, filename in files.items():

    aliases = {}

    for r in rows:

        if r["species"] == sp:

            keys = [r["source_id"]]

            if filename.endswith(".gff3"):
                keys.extend(r["other_ids"].split("|"))

            for key in keys:

                if key not in ("", ".") and aliases.setdefault(key, r["source_id"]) != r["source_id"]:
                    raise ValueError(f"Ambiguous ID: {sp} {key}")

    with (root / "00_reference" / sp / filename).open() as f:

        for line in f:

            if line.startswith("##FASTA"):
                break

            t = line.rstrip().split("\t")

            if len(t) != 9 or t[2] not in ("gene", "mRNA", "transcript", "CDS", "start_codon", "stop_codon"):
                continue

            kind, attrs = t[2], t[8]

            if filename.endswith(".gtf"):

                a = dict(re.findall(r'(\w+)\s+"([^"]*)"', attrs))

                g = a.get("gene_id", "")

                pairs = [(g, a.get("transcript_id") or g)]

            else:

                a = dict(x.strip().split("=", 1) for x in attrs.split(";") if "=" in x)

                ids = a.get("ID", "") if kind in ("gene", "mRNA", "transcript") else a.get("Parent", "")

                pairs = [(tx, tx) for tx in ids.split(",")]

            for key, tx in pairs:

                if key not in aliases:
                    continue

                k = (sp, aliases[key])

                if re.search(r'\bpartial(?:=|\s+)"?(true|1)\b|\b(start_range|end_range)=', attrs, re.I):
                    flags[k].add("partial_feature")

                if re.search(r'\bcds_(start|end)_NF\b', attrs, re.I):
                    flags[k].add("end_unconfirmed")

                if kind == "CDS":

                    models[k][tx].add((t[0], int(t[3]), int(t[4]), t[6], t[7]))

                elif kind in ("start_codon", "stop_codon"):

                    ends[k, tx].add(kind)


# 3. assess individual inventory records
for r in rows:

    sp, gid, status = r["species"], r["source_id"], r["model_status"]

    k = (sp, gid)

    issues = flags[k]

    r.update(assessment_source=".", assessment=".", transcript_count=".", cds_segments=".", cds_bp=".", end_features=".", notes=".")


    # G. ussuriensis
    if sp == "G_ussuriensis":

        q = qc[gid]

        r.update(assessment_source="Document9", cds_bp=q["CDS_length_bp"], notes=q["Status"])

        if r["role"] == "core":

            bad = [c for c in ("In_core", "CDS_in_frame", "CDS_protein_match") if q[c].lower() != "true"]

            bad += [c for c in ("Protein_internal_stops", "Translated_internal_stops") if int(q[c]) != 0]

            r["assessment"] = "review" if bad else "curated_consistent"

            if bad:
                r["notes"] += "," + ",".join(bad)

        else:

            r["assessment"] = status


    # G. shedaoensis
    elif sp == "G_shedaoensis":

        r.update(assessment_source="Step1", assessment=status, notes=r["role"])


    # N. naja
    elif sp == "N_naja":

        label = "catalog_only" if r["local_id"] == "." else "catalog_" + status

        r.update(assessment_source="Suryamohan_2020_S6b", assessment=label, notes=r["genomic_context"])


    # C. adamanteus and C. gasperettii
    elif sp in files:

        txs = models[k]

        r.update(assessment_source=files[sp], transcript_count=len(txs))

        if len(txs) != 1:

            issues.add("multiple_transcripts" if txs else "no_CDS_match")

            r["assessment"] = "review"

        else:

            tx, parts = next(iter(txs.items()))

            seg = sorted(parts, key=lambda x: x[1])

            size = sum(b - a + 1 for _, a, b, _, _ in seg)

            r.update(cds_segments=len(seg), cds_bp=size, end_features=",".join(sorted(ends[k, tx])) or "none")


            # chromosome and strand consistency
            if any(x[0] != r["seqid"] or x[3] != r["strand"] for x in seg):

                issues.add("seqid_or_strand")


            # coordinate consistency
            if (seg[0][1], max(x[2] for x in seg)) != (int(r["start"]), int(r["end"])):

                issues.add("span_mismatch")


            # overlapping CDS segments
            if any(x[2] >= y[1] for x, y in zip(seg, seg[1:])):

                issues.add("overlapping_CDS")


            # CDS phase consistency
            if r["strand"] == "-":

                seg.reverse()

            phases = {"0", "1", "2"}

            if any(x[4] not in phases | {"."} for x in seg):

                issues.add("invalid_phase")

            for x, y in zip(seg, seg[1:]):

                if x[4] in phases and y[4] in phases and (int(x[4]) - (x[2]-x[1]+1)) % 3 != int(y[4]):

                    issues.add("phase_conflict")

            if "partial_feature" not in issues and (size % 3 or seg[0][4] in ("1", "2")):

                issues.add("frame_or_boundary")


            # assign assessment status
            if issues - {"partial_feature", "end_unconfirmed"}:

                r["assessment"] = "review"

            elif "partial_feature" in issues:

                r["assessment"] = "partial_annotation"

            elif "end_unconfirmed" in issues:

                r["assessment"] = "ends_unverified"

            else:

                r["assessment"] = "both_ends_annotated" if len(ends[k, tx]) == 2 else "ends_unverified"

        r["notes"] = ",".join(sorted(issues)) or "."

    else:

        raise ValueError(f"Unexpected species: {sp}")


# 4. export updated assessment
out.parent.mkdir(parents=True, exist_ok=True)

with out.open("w", newline="") as f:

    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")

    w.writeheader()

    w.writerows(rows)


# 5. summarize results
print("Species\tFamily\tRecords\tAssessment")

for sp, fam in dict.fromkeys((r["species"], r["family"]) for r in rows):

    group = [r for r in rows if (r["species"], r["family"]) == (sp, fam)]

    counts = Counter(r["assessment"] for r in group)

    print(sp, fam, len(group), ", ".join(f"{k}={n}" for k, n in counts.items()), sep="\t")


# 6. report records requiring review
for r in rows:

    if r["assessment"] == "review":

        print("REVIEW", r["species"], r["source_id"], r["notes"], sep="\t")

print("Records:", len(rows))
print(out)

PY
```

The output will look like this:
| Species | Family | Records | Assessment |
|---|---|---:|---|
| *G. ussuriensis* | PLA2 | 6 | 5 curated consistent, 1 disrupted |
| *G. ussuriensis* | SVMP | 19 | 17 curated consistent, 2 unresolved |
| *G. shedaoensis* | PLA2 | 5 | 4 intact, 1 unresolved |
| *G. shedaoensis* | SVMP | 2 | 1 intact, 1 partial |
| *C. adamanteus* | PLA2 | 5 | 5 ends unverified |
| *C. adamanteus* | SVMP | 23 | 23 ends unverified |
| *C. gasperettii* | PLA2 | 4 | 3 ends unverified, 1 requiring review |
| *C. gasperettii* | SVMP | 14 | 14 ends unverified |
| *N. naja* | PLA2 | 3 | 3 catalog complete |
| *N. naja* | SVMP | 8 | 5 catalog complete, 2 catalog incomplete, 1 catalog only |
| **Total** | | **89** | **23 PLA2 and 66 SVMP records** |

In summary:
- All 22 core G. ussuriensis candidates were consistent with previous curation results.
- Existing G. shedaoensis and N. naja classifications were retained.
- 45 records from C. adamanteus and C. gasperettii showed no detected structural inconsistencies, although their coding boundaries remain unverified.
- Only one additional record, gene-23184 in C. gasperettii, was flagged for review due to multiple annotated transcripts. This gene was previously classified as a putative PLA2G2E homolog.

#### Evaluate homology evidence and resolve remaining classification uncertainties

#### PLA2
The following script combines existing classification labels, gene model assessments and conserved marker assignments. It preserves all original records and existing inclusion decisions. 

The expected output is:
- 23 PLA2 records
- 22 assigned locus IDs
- One unresolved locus assignment in G. shedaoensis
```sh
# 0. activate conda env
conda activate funannotate

# 1. consolidate existing PLA2 classification evidence
python - <<'PY'
import csv
from collections import defaultdict
from pathlib import Path

root = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2")
work = root / "05_classification"
out = work / "step5_3_1_PLA2_evidence.tsv"

def pla2(path):
    with path.open(newline="") as f:
        return [r for r in csv.DictReader(f, delimiter="\t") if r["family"] == "PLA2"]

rows = pla2(work / "step5_2_model_assessment.tsv")

# Index existing marker assignments by species and exact gene ID.
markers = defaultdict(list)
for a in pla2(work / "step5_1_anchor_globOG.tsv"):
    if a["candidate_id"] not in ("", "."):
        markers[a["species"], a["candidate_id"]].append(a)

hits = defaultdict(list)
for h in pla2(root / "04_curation/step4_naja_overlap.tsv"):
    if h["local_id"] not in ("", "."):
        hits[h["catalog_id"]].append(h)

# Carry forward the more specific labels recorded in Steps 2 and 4.
def prior_label(r, ids):
    if r["species"] == "C_adamanteus":
        return r["source_id"]
    if r["species"] == "N_naja" and r["role"] == "group_II_label":
        return "group_II"
    if r["species"] == "C_gasperettii":
        labels = {"23184": "putative_PLA2G2E", "pla2g2f": "PLA2G2F",
                  "cg-pla2-gd": "CG-PLA2-gD", "cg-pla2-gc": "CG-PLA2-gC"}
        for ident in sorted(ids):
            key = ident.lower()
            if key.startswith(("gene-", "rna-")):
                key = key.split("-", 1)[1]
            if key in labels:
                return labels[key]
    return "."

print("Species\tSource_ID\tPrior_label\tRole\tAssessment\tLocal_ID\tSame_ID_marker\tOther_overlap")
for r in rows:
    sp, gid = r["species"], r["source_id"]
    ids = {gid, r["local_id"], *r["other_ids"].split("|")} - {"", "."}
    same, other = [], []

    for ident in sorted(ids):
        for a in markers[sp, ident]:
            same.append(f"{a['marker']}:{ident}:{a['globOG']}")

    # A second overlapping annotation is separate from the reconciled match.
    if sp == "N_naja":
        for h in hits[gid]:
            ident = h["local_id"]
            if ident in ids:
                continue
            for a in markers[sp, ident]:
                strands = h["strand"] + "/" + h["local_strand"]
                other.append(f"{a['marker']}:{ident}:{a['globOG']}:{strands}")

    r.update(prior_label=prior_label(r, ids), same_id_marker="|".join(same) or ".",
             other_marker_overlap="|".join(other) or ".")
    print(sp, gid, r["prior_label"], r["role"], r["assessment"], r["local_id"],
          r["same_id_marker"], r["other_marker_overlap"], sep="\t")

with out.open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

print("PLA2 records:", len(rows))
print("Assigned locus IDs:", len({r["locus_id"] for r in rows} - {"", "."}))
print(out)
PY
```

The output matches our expectations. All 23 PLA2 records were retained, with 22 assigned locus IDs and one unresolved annotation.
| Species | Source ID | Prior label | Role | Assessment | Local ID | Same-ID marker | Other overlap |
|---|---|---|---|---|---|---|---|
| *G. ussuriensis* | PLA2-2 | — | core | curated_consistent | — | — | — |
| *G. ussuriensis* | PLA2-3 | — | core | curated_consistent | — | — | — |
| *G. ussuriensis* | PLA2-4 | — | disrupted | disrupted | — | — | — |
| *G. ussuriensis* | PLA2-5 | — | core | curated_consistent | — | — | — |
| *G. ussuriensis* | PLA2-6 | — | core | curated_consistent | — | — | — |
| *G. ussuriensis* | PLA2-7 | — | core | curated_consistent | — | — | — |
| *G. shedaoensis* | Gshe_Contig255_G00046 | — | divergent | intact | — | — | — |
| *G. shedaoensis* | PLA2-1 | — | provisional | intact | — | — | — |
| *G. shedaoensis* | PLA2-2 | — | provisional | intact | — | — | — |
| *G. shedaoensis* | Gshe_Contig255_G00048 | — | provisional | intact | — | — | — |
| *G. shedaoensis* | Gshe_Contig255_G00049 | — | possible_merge | unresolved | — | **MUL1¹** | — |
| *C. adamanteus* | PLA2-E | PLA2-E | additional_homolog | ends_unverified | — | — | — |
| *C. adamanteus* | PLA2-B | PLA2-B | published | ends_unverified | — | — | — |
| *C. adamanteus* | PLA2-C | PLA2-C | published | ends_unverified | — | — | — |
| *C. adamanteus* | PLA2-A | PLA2-A | published | ends_unverified | — | — | — |
| *C. adamanteus* | PLA2-D | PLA2-D | additional_homolog | ends_unverified | — | — | — |
| *C. gasperettii* | gene-23184 | putative_PLA2G2E | neighbor | review | — | — | — |
| *C. gasperettii* | CG-PLA2-gD | CG-PLA2-gD | published | ends_unverified | — | — | — |
| *C. gasperettii* | CG-PLA2-gC | CG-PLA2-gC | published | ends_unverified | — | — | — |
| *C. gasperettii* | Pla2g2F | PLA2G2F | neighbor | ends_unverified | — | — | — |
| *N. naja* | Nana37624 | group_II | group_II_label | catalog_complete | gene-E2320_006364 | — | **OTUD3²** |
| *N. naja* | Nana37625 | group_II | group_II_label | catalog_complete | gene-E2320_006365 | — | — |
| *N. naja* | Nana37627 | group_II | group_II_label | catalog_complete | gene-E2320_006357 | — | — |

#### SVMP
Run the script below to consolidate the SVMP records:
```sh
# 0. activate conda env
conda activate funannotate

# 1. consolidate existing SVMP classification evidence
python - <<'PY'

import csv
from collections import defaultdict
from pathlib import Path

root = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2")

work = root / "05_classification"

src = work / "step5_2_model_assessment.tsv"
out = work / "step5_3_3_SVMP_evidence.tsv"


# 1. Keep every SVMP record, including those without a locus ID.
with src.open(newline="") as f:

    reader = csv.DictReader(f, delimiter="\t")

    fields = reader.fieldnames

    rows = [r for r in reader if r["family"] == "SVMP"]

if not rows:
    raise ValueError("No SVMP records found")


# 2. Group by existing classifications without changing any decisions.
groups = defaultdict(list)

for r in rows:

    key = (r["species"], r["role"], r["assessment"], r["genomic_context"])

    groups[key].append(r)


def loci(records):

    return {(r["species"], r["locus_id"]) for r in records if r["locus_id"] not in ("", ".")}


print("Species\tRole\tAssessment\tContext\tRecords\tLocus_IDs\tUnassigned")

for key, group in groups.items():

    missing = [r["source_id"] for r in group if r["locus_id"] in ("", ".")]

    print(*key, len(group), len(loci(group)), ",".join(missing) or ".", sep="\t")


# 3. Export original records in their original order.
with out.open("w", newline="") as f:

    writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")

    writer.writeheader()

    writer.writerows(rows)


print("SVMP records:", len(rows))
print("Distinct assigned locus IDs:", len(loci(rows)))
print(out)

PY
```

The output should look like this:
| Species | Role | Assessment | Genomic context | Records | Assigned locus IDs | Unassigned records |
|---|---|---|---|---:|---:|---|
| *G. ussuriensis* | core | curated_consistent | cluster | 17 | 17 | — |
| *G. ussuriensis* | overlap_16_17 | unresolved | uncertain | 2 | 0 | SVMP-16, SVMP-17 |
| *G. shedaoensis* | chromosomal | intact | incomplete | 1 | 1 | — |
| *G. shedaoensis* | boundary_partial | partial | incomplete | 1 | 1 | — |
| *C. adamanteus* | published | ends_unverified | cluster | 23 | 23 | — |
| *C. gasperettii* | ancestor_like | ends_unverified | outside_cluster | 1 | 1 | — |
| *C. gasperettii* | published | ends_unverified | cluster | 13 | 13 | — |
| *N. naja* | catalog_complete | catalog_only | catalog_only | 1 | 0 | Nana28324 |
| *N. naja* | catalog_complete | catalog_complete | matched_span | 5 | 5 | — |
| *N. naja* | catalog_incomplete | catalog_incomplete | matched_span | 2 | 2 | — |
| **Total** | | | | **66** | **63** | **3** |

The species-by-species breakdown is as follows:

1. G. ussuriensis
- All 17 curated core SVMP models passed the previous gene integrity assessment.
- SVMP-16 and SVMP-17 remain unresolved due to their overlapping annotations.
- Neither unresolved record was assigned an independent locus ID.
The current inventory therefore contains 17 confidently assigned SVMP loci and two unresolved annotation records.

2. G. shedaoensis
- One intact and one partial SVMP model were identified.
- Both models have assigned locus IDs.
- The genomic context remains incomplete because the SVMP region potentially extends beyond the assembled chromosome boundary. Therefore, the complete SVMP copy number and cluster organization cannot be reliably determined. The partial model also cannot be confidently classified as a pseudogene.

3. C. adamanteus
- All 23 published SVMP annotations have assigned locus IDs.
- All occur within the SVMP cluster.
- All received the ends_unverified assessment.
The existing annotations passed the structural consistency checks, although their coding boundaries have not been independently verified.

4. C. gasperettii
- Thirteen published SVMP annotations occur within the cluster.
- One additional ancestor-like homolog occurs outside the cluster.
- All 14 models have assigned locus IDs and unverified coding boundaries.
The distinction between 13 clustered SVMP annotations and 14 total SVMP-associated annotations should be maintained.

5. N. naja
- Five catalog-complete models correspond to local genome annotations.
- Two catalog-incomplete models also correspond to local genome annotations.
- One catalog-complete model, Nana28324, lacks a corresponding local annotation.

#### Determine eligibility for microsynteny and phylogeny separately
We have completed the inventory reconciliation, flanking gene assessment, gene model assessment and classification review for both families. We can now consolidate these results into a single inventory containing 89 annotation records, with separate eligibility decisions for each analysis.
```sh
# 0. activate conda env
conda activate funannotate

# 1. determine eligibility for microsynteny and phylogeny
python - <<'PY'

import csv
from collections import Counter, defaultdict
from pathlib import Path

root = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2")

work = root / "05_classification"

out = work / "step5_4_eligibility.tsv"


# 1. Read both evidence tables without joining on missing locus IDs.
rows = []

for name in ("step5_3_1_PLA2_evidence.tsv", "step5_3_3_SVMP_evidence.tsv"):

    with (work / name).open(newline="") as f:

        batch = list(csv.DictReader(f, delimiter="\t"))

        if not batch:
            raise ValueError(f"No records in {name}")

        rows.extend(batch)


# 2. Apply the interval evidence from Step 5.1.
conditional = {
    ("G_shedaoensis", "PLA2"): "MUL1_boundary_unresolved",
    ("N_naja", "PLA2"): "OTUD3_overlaps_interval"
}


def map_decision(r):

    status = r["map_status"]

    key = r["species"], r["family"]

    if status == "exclude":
        return "exclude", r["genomic_context"]

    if status == "context":
        return "context", "catalog_only" if r["assessment"] == "catalog_only" else r["role"]

    if r["locus_id"] in ("", "."):
        return "exclude", "unassigned_locus"

    if key in conditional:
        return "conditional", conditional[key]

    if status != "planned":
        return "conditional", status

    return "include", r["genomic_context"]


# 3. Evaluate tree eligibility independently of map eligibility.
def tree_decision(r):

    a = r["assessment"]

    if r["tree_status"] == "exclude" or a in ("partial", "catalog_incomplete", "disrupted", "unresolved", "catalog_only"):
        return "exclude", a

    if r["locus_id"] in ("", "."):
        return "exclude", "unassigned_locus"

    reasons = []

    if r["tree_status"] != "planned":
        reasons.append(r["role"])

    if a not in ("curated_consistent", "intact", "catalog_complete"):
        reasons.append(r["notes"] if a == "review" else a)

    if reasons:
        return "review", "|".join(reasons)

    return "candidate", a


# 4. Preserve original fields and add both decisions and reasons.
counts = defaultdict(Counter)

for r in rows:

    m, mr = map_decision(r)

    t, tr = tree_decision(r)

    r.update(map_use=m, map_reason=mr, tree_use=t, tree_reason=tr)

    counts[r["species"], r["family"]].update(["map_" + m, "tree_" + t])


fields = list(dict.fromkeys(k for r in rows for k in r))

with out.open("w", newline="") as f:

    w = csv.DictWriter(f, fieldnames=fields, restval=".", delimiter="\t", lineterminator="\n")

    w.writeheader()

    w.writerows(rows)


# 5. Count records separately for each analysis.
cols = "map_include map_conditional map_context map_exclude tree_candidate tree_review tree_exclude".split()

print("Species", "Family", *cols, sep="\t")

counts["Total", "both"] = sum(counts.values(), Counter())

for (sp, fam), c in counts.items():

    print(sp, fam, *(c[k] for k in cols), sep="\t")

print("Records:", len(rows))
print(out)

PY
```

The output can be summarized like so:
| Analysis | Eligibility | PLA2 | SVMP | Total |
|---|---|---:|---:|---:|
| Microsynteny | Include | 12 | 60 | 72 |
| | Conditional | 6 | 0 | 6 |
| | Genomic context | 4 | 1 | 5 |
| | Exclude | 1 | 5 | 6 |
| Phylogeny | Candidate | 8 | 23 | 31 |
| | Review | 13 | 37 | 50 |
| | Exclude | 2 | 6 | 8 |

Below are the excluded regions:
| Species | Family | Gene ID | Microsynteny | Phylogeny | Reason for exclusion |
|---|---|---|---|---|---|
| *G. ussuriensis* | PLA2 | PLA2-4 | Context | **Exclude** | Disrupted gene model |
| *G. ussuriensis* | SVMP | SVMP-16 | **Exclude** | **Exclude** | Unresolved overlapping annotation |
| *G. ussuriensis* | SVMP | SVMP-17 | **Exclude** | **Exclude** | Unresolved overlapping annotation |
| *G. shedaoensis* | PLA2 | Gshe_Contig255_G00049 | **Exclude** | **Exclude** | Potentially merged model associated with MUL1 |
| *G. shedaoensis* | SVMP | SVMP-1 | **Exclude** | Candidate | Incompletely assembled genomic region |
| *G. shedaoensis* | SVMP | Gshe_Contig7_G00267 | **Exclude** | **Exclude** | Partial model near chromosome boundary |
| *C. gasperettii* | SVMP | rna-SVMP-ancestor-1 | **Exclude** | Review | Located outside the focal SVMP cluster |
| *N. naja* | SVMP | Nana28324 | Context | **Exclude** | No corresponding local gene model |
| *N. naja* | SVMP | Nana28329 | Include | **Exclude** | Incomplete ORF in published catalog |
| *N. naja* | SVMP | Nana28334 | Include | **Exclude** | Incomplete ORF in published catalog |