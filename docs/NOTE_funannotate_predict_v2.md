## Re-running `funannotate` gene prediction with modified parameters and supplied protein evidence
After running funannotate from top to bottom, I checked the protein BUSCO score for the G. ussuriensis. I realized some potential mistakes I've made in my initial run. For example, SNAP used in the "predict" step predicted biologically unrealistic number of proteins, and I also realized that I ran GeneMark with 


First, let's create a directory to put the comparison proteomes in:
```sh
ROOT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/"
proteomes_path="${ROOT}/proteomes"
additional_prot_path="${ROOT}/proteomes/additional_prot"

mkdir -p ${proteome_path} ${additional_prot_path}
cd ${additional_prot_path}
```

For C. adamanteus, G. sheadoensis, and C. gasperettii we already have protein fasta from our previous genome downloads for synteny analysis. Let's symlink them:
```sh
# destination path
DEST="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/proteomes/additional_prot"

# C. adamanteus
ln -s "/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/assemblies_synteny/Crotalus_adamanteus/Crotalus_adamanteus.protein.faa" "${DEST}/Crotalus_adamanteus.protein.faa"

# G. shedaoensis
ln -s "/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/assemblies_synteny/Gloydius_shedaoensis/Gloydius_shedaoensis.protein.faa" "${DEST}/Gloydius_shedaoensis.protein.faa"

# C. gasperettii
ln -s "/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/assemblies_synteny/Cerastes_gasperettii/Cerastes_gasperettii.protein.faa" "${DEST}/Cerastes_gasperettii.protein.faa"
```
We are gonna download a new C. viridis from an updated reference genome, because the proteome from the previous reference genome had some issues with protein quality (e.g., numerous internal stops).

Next, let's download additional pitviper proteomes that are available:
```sh
### SET DESTINATION DIRECTORY
DEST="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/proteomes/additional_prot"

mkdir -p "${DEST}/raw"
cd "${DEST}"

### C. tigris
PREFIX="GCF_016545835.1_ASM1654583v1"
URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/016/545/835/${PREFIX}"

# download protein FASTA
wget -c -P raw "${URL}/${PREFIX}_protein.faa.gz"

# download feature table for longest-isoform extraction
wget -c -P raw "${URL}/${PREFIX}_feature_table.txt.gz"

# decompress protein FASTA
gzip -dc "raw/${PREFIX}_protein.faa.gz" > Crotalus_tigris.protein.faa


### C. viridis UTA_CroVir_4.1
mkdir -p raw

PREFIX="GCF_059756665.1_UTA_croVir_4.1"
URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/059/756/665/${PREFIX}"

# download protein FASTA and feature table
wget -c -P raw "${URL}/${PREFIX}_protein.faa.gz"
wget -c -P raw "${URL}/${PREFIX}_feature_table.txt.gz"

# decompress and replace old proteome (without overwriting symlink target)
gzip -t "raw/${PREFIX}_protein.faa.gz" && \
gzip -dc "raw/${PREFIX}_protein.faa.gz" > raw/Crotalus_viridis.RefSeq.protein.faa && \
ln -sfn "$(realpath raw/Crotalus_viridis.RefSeq.protein.faa)" Crotalus_viridis.protein.faa

# verify
ls -lh Crotalus_viridis.protein.faa
grep -c '^>' Crotalus_viridis.protein.faa

### P. mucrosquamatus
PREFIX="GCF_001527695.2_P.Mucros_1.0"
URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/527/695/${PREFIX}"

# download protein FASTA
wget -c -P raw "${URL}/${PREFIX}_protein.faa.gz"

# download feature table
wget -c -P raw "${URL}/${PREFIX}_feature_table.txt.gz"

# decompress protein FASTA
gzip -dc "raw/${PREFIX}_protein.faa.gz" > Protobothrops_mucrosquamatus.protein.faa


### D. acutus
# download protein FASTA
wget -c "https://s3.ap-northeast-1.wasabisys.com/gigadb-datasets/live/pub/10.5524/102001_103000/102426/Deinagkistrodon.acutus.pep" -O Deinagkistrodon_acutus.protein.faa

# download gene annotation
wget -c "https://s3.ap-northeast-1.wasabisys.com/gigadb-datasets/live/pub/10.5524/102001_103000/102426/Deinagkistrodon.acutus.gff" -O raw/Deinagkistrodon_acutus.annotation.gff

### T. albolabris
cd /home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/proteomes/additional_prot

URL="https://download.cncb.ac.cn/gwh/Animals/Trimeresurus_albolabris_Trimeresurus_albolabris_v1_GWHJNIF00000000.1"

# download protein FASTA
wget -c "${URL}/GWHJNIF00000000.1.Protein.faa.gz"

# decompress
gzip -t GWHJNIF00000000.1.Protein.faa.gz && gzip -dc GWHJNIF00000000.1.Protein.faa.gz > Trimeresurus_albolabris.protein.faa

# count proteins
grep -c '^>' Trimeresurus_albolabris.protein.faa
```

Now, let's run compleasm in protein mode on these 7 proteomes:
```sh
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
```

Once this finishes running, inspect the outputs:
```sh
OUT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/proteomes/compleasm"

column -t -s $'\t' "${OUT}/compleasm_proteome_summary_ranked.tsv"
cat "${OUT}/failed_proteomes.txt"
```
This should look like this:
| Species | Complete | Duplicated | Fragmented | Missing |
|---|---:|---:|---:|---:|
| *C. tigris* | 93.79% | 57.50% | 1.16% | 5.05% |
| *C. viridis* | 92.64% | 55.21% | 1.11% | 6.24% |
| *G. shedaoensis* | 90.19% | 10.12% | 1.95% | 7.86% |
| *P. mucrosquamatus* | 89.15% | 20.06% | 3.86% | 7.00% |
| *T. albolabris* | 88.25% | 9.35% | 2.09% | 9.66% |
| *C. gasperettii* | 86.79% | 21.53% | 3.86% | 9.35% |
| *C. adamanteus* | 76.15% | 8.25% | 9.37% | 14.48% |
| *D. acutus* | 74.88% | 7.68% | 7.58% | 17.54% |

Now, let's extract the longest isoforms from these proteomes. Because these proteomes are derived from genomes that were annotated using different pipelines, we will have to use different strategies for each one. For RefSeq annotated genomes, we can just use the RefSeq feature table to identify the genes. For other non-RefSeq genomes, we can use GFF3 annotations to establish gene–transcript–CDS relationships through their parent attributes.

We will also establish some filtering rules too.

We will remove/exclude:
  - Terminal stop symbols
  - Internal `*` or `.`
  - `LOW QUALITY PROTEIN` designation

We will retain:
  - Partial proteins (but prefer non-partial isoforms)
  - Ambiguous amino acids (X)
  - Short proteins
  - Genuine duplicated genes

For alternative isoforms, we will select thelongest valid representative per gene.

Run the script below:
```sh
conda activate funannotate

python3 - <<'PY'
from pathlib import Path
from collections import defaultdict, Counter
from functools import lru_cache
from urllib.parse import unquote
from Bio import SeqIO
from Bio.Seq import Seq
from copy import copy
import csv
import gzip
import re
import shutil


#####  directories

project = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo")

indir = project / "annotation/proteomes/additional_prot"
outdir = project / "annotation/proteomes/additional_prot_longest"
synteny = project / "synteny/assemblies_synteny"

mapdir = outdir / "mapping"
rejectdir = outdir / "rejected"

# C. adamanteus annotation
adamanteus_gff = synteny / "Crotalus_adamanteus/Crotalus_adamanteus.annotation.gff3"

# identify input proteomes
proteomes = sorted(indir.glob("*.protein.faa"))

if not proteomes:
    raise SystemExit("No proteomes found")

if not adamanteus_gff.is_file():
    raise SystemExit(f"Missing GFF3: {adamanteus_gff}")


#####  RefSeq assemblies

refseq = {
    "Crotalus_tigris": "GCF_016545835.1",
    "Crotalus_viridis": "GCF_059756665.1",
    "Protobothrops_mucrosquamatus": "GCF_001527695.2"
}


#####  utility functions

def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def find_one(paths):

    paths = sorted(p for p in paths if p.is_file())

    if len(paths) != 1:
        raise ValueError(f"Expected one annotation file; found: {paths}")

    return paths[0]


#####  check input files before removing previous outputs

for path in proteomes:

    if not path.is_file() or path.stat().st_size == 0:
        raise SystemExit(f"Missing or empty proteome: {path}")

for species, accession in refseq.items():

    find_one((indir / "raw").glob(f"{accession}*feature_table.txt*"))


#####  remove previous outputs and create fresh directories

if outdir.is_symlink():
    raise SystemExit(f"Output directory is a symbolic link: {outdir}")

if outdir.exists():

    print(f"Removing previous outputs: {outdir}")

    shutil.rmtree(outdir)

for directory in [outdir, mapdir, rejectdir]:

    directory.mkdir(parents=True, exist_ok=True)


#####  RefSeq feature table mapping

def read_feature_table(path):

    mapping = defaultdict(set)

    with open_text(path) as handle:

        reader = csv.DictReader(handle, delimiter="\t")

        reader.fieldnames = [
            x.lstrip("# ").strip().lower()
            for x in reader.fieldnames
        ]

        required = {"feature", "product_accession", "geneid"}

        if not required.issubset(reader.fieldnames):
            raise ValueError(f"Unexpected columns: {reader.fieldnames}")

        for row in reader:

            if row["feature"] != "CDS":
                continue

            protein = row["product_accession"].strip()
            gene = row["geneid"].strip()

            if protein and gene not in {"", "-", "0"}:

                mapping[protein].add(gene)

    return mapping


#####  GFF3 protein-to-gene mapping

def read_gff(path):

    parents = defaultdict(set)
    genes = set()
    cds = []

    with open_text(path) as handle:

        for line in handle:

            if line.startswith("##FASTA"):
                break

            if line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 9:
                continue

            feature = fields[2]

            attrs = {}

            for item in fields[8].split(";"):

                if "=" in item:

                    key, value = item.split("=", 1)

                    attrs[key] = value

            fid = unquote(attrs.get("ID", ""))

            pids = {
                unquote(x)
                for x in attrs.get("Parent", "").split(",")
                if x
            }

            if fid:

                parents[fid].update(pids)

            if feature in {"gene", "pseudogene"} and fid:

                genes.add(fid)

            if feature == "CDS":

                proteins = set()

                for key in ["protein_id", "Name", "ID"]:

                    value = unquote(attrs.get(key, ""))

                    if value:

                        proteins.add(value)

                        if value.startswith("cds-"):

                            proteins.add(value[4:])

                cds.append((proteins, pids))


    @lru_cache(maxsize=None)
    def find_gene(fid):

        if fid in genes:
            return frozenset([fid])

        result = set()

        for parent in parents.get(fid, []):

            result.update(find_gene(parent))

        return frozenset(result)


    mapping = defaultdict(set)

    for proteins, pids in cds:

        gene_ids = set()

        for pid in pids:

            gene_ids.update(find_gene(pid))

        for protein in proteins:

            mapping[protein].update(gene_ids)

    return mapping


#####  FASTA header-based mapping

def header_gene(species, record):

    if species == "Cerastes_gasperettii":

        match = re.search(r"\bgene=(\S+)", record.description)

    elif species == "Trimeresurus_albolabris":

        match = re.search(r"\bGene=(\S+)", record.description)

    elif species == "Gloydius_shedaoensis":

        match = re.fullmatch(r"(.+)\.t\d+", record.id)

    elif species == "Deinagkistrodon_acutus":

        match = re.fullmatch(r"(.+)-mRNA-\d+", record.id)

    else:

        match = None

    return match.group(1) if match else None


#####  protein sequence quality filtering

allowed = set("ACDEFGHIKLMNPQRSTVWYBXZJUO")


def clean_sequence(record):

    seq = str(record.seq).upper()

    # remove a single terminal stop symbol
    if seq.endswith(("*", ".")):

        seq = seq[:-1]

    if not seq:
        return None, "empty_sequence"

    if "*" in seq:
        return None, "internal_stop"

    if "." in seq:
        return None, "internal_dot"

    if set(seq) - allowed:
        return None, "invalid_character"

    if "LOW QUALITY PROTEIN" in record.description.upper():
        return None, "low_quality_protein"

    return seq, None


#####  summary table

summary = outdir / "longest_isoform_summary.tsv"

columns = [
    "Species",
    "Original_proteins",
    "Mapped_proteins",
    "Unmapped_proteins",
    "Mapped_genes",
    "Quality_rejected",
    "Genes_without_valid_isoform",
    "Alternative_isoforms_removed",
    "Representative_proteins",
    "Retained_pct",
    "Status"
]

failed = []


with summary.open("w") as report:

    writer = csv.writer(report, delimiter="\t", lineterminator="\n")

    writer.writerow(columns)


    #####  process each proteome

    for path in proteomes:

        species = path.name.replace(".protein.faa", "")

        print(f"\n{'=' * 65}")
        print(species)
        print("=" * 65)

        n_original = 0

        try:

            records = list(SeqIO.parse(str(path), "fasta"))

            n_original = len(records)

            if not records:
                raise ValueError("Empty proteome")

            ids = Counter(r.id for r in records)

            if any(n > 1 for n in ids.values()):
                raise ValueError("Duplicate protein identifiers")


            #####  establish gene-protein mapping

            if species in refseq:

                accession = refseq[species]

                table = find_one(
                    (indir / "raw").glob(
                        f"{accession}*feature_table.txt*"
                    )
                )

                print(f"Mapping source: {table}")

                mapping = read_feature_table(table)


            elif species == "Crotalus_adamanteus":

                # explicitly use the selected GFF3
                gff = adamanteus_gff

                print(f"Mapping source: {gff}")

                mapping = read_gff(gff)


            else:

                mapping = None

                print("Mapping source: FASTA headers")


            #####  group proteins by gene

            groups = defaultdict(list)

            unmapped = []

            mapfile = mapdir / f"{species}.protein_to_gene.tsv"

            with mapfile.open("w") as handle:

                handle.write("Protein_ID\tGene_ID\tMapping_status\n")

                for record in records:

                    if mapping is None:

                        gene = header_gene(species, record)

                        candidates = {gene} if gene else set()

                    else:

                        candidates = mapping.get(record.id, set())

                    if len(candidates) != 1:

                        unmapped.append(record)

                        status = "AMBIGUOUS" if candidates else "UNMAPPED"

                        handle.write(
                            f"{record.id}\t"
                            f"{','.join(sorted(candidates)) or 'NA'}\t"
                            f"{status}\n"
                        )

                        continue

                    gene = next(iter(candidates))

                    groups[gene].append(record)

                    handle.write(f"{record.id}\t{gene}\tPASS\n")


            n_unmapped = len(unmapped)
            n_mapped = n_original - n_unmapped

            print(f"Original proteins: {n_original}")
            print(f"Mapped proteins:   {n_mapped}")
            print(f"Unmapped proteins: {n_unmapped}")
            print(f"Mapped genes:      {len(groups)}")


            #####  require complete unambiguous mapping

            if unmapped:

                SeqIO.write(
                    unmapped,
                    str(rejectdir / f"{species}.unmapped.faa"),
                    "fasta"
                )

                writer.writerow([
                    species,
                    n_original,
                    n_mapped,
                    n_unmapped,
                    len(groups),
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "NA",
                    "INCOMPLETE_MAPPING"
                ])

                failed.append(species)

                report.flush()

                print("WARNING: Incomplete or ambiguous mapping")
                print("Skipping this species")

                continue


            #####  quality filtering and isoform selection

            representatives = []
            rejected = []
            alternatives = []

            rejected_counts = Counter()

            genes_lost = 0

            selection_file = mapdir / f"{species}.isoform_selection.tsv"

            with selection_file.open("w") as handle:

                handle.write("Gene_ID\tProtein_ID\tLength_aa\tStatus\n")

                for gene, isoforms in sorted(groups.items()):

                    valid = []

                    for record in isoforms:

                        seq, reason = clean_sequence(record)

                        if reason:

                            rejected.append(record)

                            rejected_counts[reason] += 1

                            handle.write(
                                f"{gene}\t{record.id}\t"
                                f"{len(record.seq)}\t{reason}\n"
                            )

                            continue

                        cleaned = copy(record)

                        cleaned.seq = Seq(seq)

                        valid.append(cleaned)

                    if not valid:

                        genes_lost += 1

                        continue

                    # selection priority:
                    # 1. non-partial annotation
                    # 2. longest protein
                    # 3. fewest X residues
                    # 4. protein ID as deterministic tie-breaker

                    valid.sort(
                        key=lambda r: (
                            bool(re.search(
                                r"\bpartial\b",
                                r.description,
                                re.IGNORECASE
                            )),
                            -len(r.seq),
                            str(r.seq).count("X"),
                            r.id
                        )
                    )

                    best = valid[0]

                    representatives.append(best)

                    alternatives.extend(valid[1:])

                    handle.write(
                        f"{gene}\t{best.id}\t"
                        f"{len(best.seq)}\tSELECTED\n"
                    )

                    for record in valid[1:]:

                        handle.write(
                            f"{gene}\t{record.id}\t"
                            f"{len(record.seq)}\tALTERNATIVE\n"
                        )


            #####  validate protein accounting

            assert (
                len(representatives)
                + len(rejected)
                + len(alternatives)
                == n_original
            )

            assert len(representatives) + genes_lost == len(groups)

            if not representatives:
                raise ValueError("No valid representative proteins")


            #####  write output FASTAs

            SeqIO.write(
                representatives,
                str(outdir / f"{species}.longest.protein.faa"),
                "fasta"
            )

            SeqIO.write(
                rejected,
                str(rejectdir / f"{species}.quality_rejected.faa"),
                "fasta"
            )

            SeqIO.write(
                alternatives,
                str(rejectdir / f"{species}.alternative_isoforms.faa"),
                "fasta"
            )


            #####  summarize results

            retained_pct = 100 * len(representatives) / n_original

            writer.writerow([
                species,
                n_original,
                n_mapped,
                n_unmapped,
                len(groups),
                len(rejected),
                genes_lost,
                len(alternatives),
                len(representatives),
                f"{retained_pct:.2f}",
                "PASS"
            ])

            print(f"Quality rejected:         {len(rejected)}")
            print(f"Genes without valid:      {genes_lost}")
            print(f"Alternative isoforms:     {len(alternatives)}")
            print(f"Representative proteins:  {len(representatives)}")
            print(f"Retained:                 {retained_pct:.2f}%")

            for reason, count in sorted(rejected_counts.items()):

                print(f"  {reason}: {count}")


        except (ValueError, OSError, KeyError) as error:

            print(f"ERROR: {error}")

            failed.append(species)

            writer.writerow(
                [species, n_original] + ["NA"] * 8 + ["ERROR"]
            )

        report.flush()


#####  final summary

print("\n" + "=" * 65)
print("LONGEST-ISOFORM EXTRACTION SUMMARY")
print("=" * 65)

print(f"Total proteomes:        {len(proteomes)}")
print(f"Successful proteomes:   {len(proteomes) - len(failed)}")
print(f"Failed proteomes:       {len(failed)}")

if failed:

    print("\nFailed species:")

    for species in failed:

        print(f"  {species}")

print(f"\nOutput directory: {outdir}")
print(f"Summary table: {summary}")

if failed:
    raise SystemExit(1)

PY
```

The output of this should look like this:
| Species | Genes before filtering | Genes lost | Percentage lost |
|---|---:|---:|---:|
| *C. gasperettii* | 26,947 | 847 | 3.14% |
| *C. adamanteus* | 21,841 | 0 | 0% |
| *C. tigris* | 19,653 | 204 | 1.04% |
| *C. viridis* | 20,278 | 1,398 | 6.89% |
| *D. acutus* | 24,402 | 0 | 0% |
| *G. shedaoensis* | 19,943 | 141 | 0.71% |
| *P. mucrosquamatus* | 20,508 | 450 | 2.19% |
| *T. albolabris* | 21,048 | 0 | 0% |


Now, let's re-run compleasm on these longest isoforms:
```sh
#!/bin/bash
#SBATCH --job-name=compleasm_longest_proteomes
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
# compleasm assessment of quality-filtered representative
# protein isoforms from eight additional viperid proteomes
#
# mode: protein
# lineage: sauropsida_odb12
# expected BUSCO orthologs: 6118
# ============================================================


# activate environment
source ~/.bash_profile
conda activate compleasm

set -euo pipefail


#####  directories and settings
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
INDIR="${PROJECT}/annotation/proteomes/additional_prot_longest"
OUTDIR="${PROJECT}/annotation/proteomes/compleasm_longest"
LIBRARY="/home/yshin/mendel-nas1/busco_downloads/lineages"
LINEAGE="sauropsida"
ODB="odb12"
EXPECTED_N=6118
THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "${OUTDIR}/logs"


#####  identify input proteomes
shopt -s nullglob

PROTEOMES=("${INDIR}"/*.longest.protein.faa)

echo
echo "============================================================"
echo "Checking input proteomes"
echo "============================================================"

if [[ ${#PROTEOMES[@]} -ne 8 ]]; then

    echo "ERROR: Expected eight proteomes"
    echo "Found: ${#PROTEOMES[@]}"

    exit 1

fi

for PROT in "${PROTEOMES[@]}"; do

    if [[ ! -s "${PROT}" || ! -r "${PROT}" ]]; then

        echo "ERROR: Empty or unreadable proteome: ${PROT}"
        exit 1

    fi

    if ! grep -q '^>' "${PROT}"; then

        echo "ERROR: Invalid FASTA file: ${PROT}"
        exit 1

    fi

    NAME=$(basename "${PROT}")
    N=$(grep -c '^>' "${PROT}")

    printf "%-55s %s proteins\n" "${NAME}" "${N}"

done


#####  check lineage database

echo
echo "============================================================"
echo "Checking Compleasm lineage database"
echo "============================================================"

if [[ ! -d "${LIBRARY}/${LINEAGE}_${ODB}" ]]; then

    echo "ERROR: Lineage database not found:"
    echo "${LIBRARY}/${LINEAGE}_${ODB}"

    exit 1

fi

echo "Lineage: ${LINEAGE}_${ODB}"
echo "Database: ${LIBRARY}/${LINEAGE}_${ODB}"
echo "Threads: ${THREADS}"


#####  run Compleasm
FAILED="${OUTDIR}/failed_proteomes.txt"

: > "${FAILED}"

for PROT in "${PROTEOMES[@]}"; do

    SPECIES=$(basename "${PROT}" .longest.protein.faa)

    OUT="${OUTDIR}/${SPECIES}"
    LOG="${OUTDIR}/logs/${SPECIES}.log"

    echo
    echo "============================================================"
    echo "Species: ${SPECIES}"
    echo "Proteins: $(grep -c '^>' "${PROT}")"
    echo "Start time: $(date)"
    echo "============================================================"

    # skip successfully completed assessments
    if [[ -s "${OUT}/summary.txt" && -f "${OUT}/.completed" ]]; then

        echo "Skipping previously completed assessment"
        cat "${OUT}/summary.txt"

        continue

    fi

    # remove incomplete results from previous attempts
    if [[ -d "${OUT}" ]]; then

        rm -rf -- "${OUT}"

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

        # verify summary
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


#####  consolidate Compleasm results

SUMMARY="${OUTDIR}/compleasm_proteome_summary.tsv"

printf "Species\tProteins\tComplete_pct\tSingle_pct\tDuplicated_pct\tFragmented_pct\tMissing_pct\tComplete_n\tSingle_n\tDuplicated_n\tFragmented_n\tMissing_n\tTotal_BUSCOs\n" > "${SUMMARY}"

for PROT in "${PROTEOMES[@]}"; do

    SPECIES=$(basename "${PROT}" .longest.protein.faa)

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


#####  rank proteomes by completeness

RANKED="${OUTDIR}/compleasm_proteome_summary_ranked.tsv"

{
    head -n 1 "${SUMMARY}"
    tail -n +2 "${SUMMARY}" | sort -t $'\t' -k3,3nr
} > "${RANKED}"


#####  print final results

echo
echo "============================================================"
echo "Compleasm summary for representative proteomes"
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
    exit 1

else

    echo "None"

fi

echo
echo "============================================================"
echo "Compleasm assessment completed"
echo "End time: $(date)"
echo "============================================================"
```

Let's inspect the results:
```sh
ROOT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/proteomes"

column -t -s $'\t' "${ROOT}/compleasm_longest/compleasm_proteome_summary_ranked.tsv"
cat "${ROOT}/compleasm_longest/failed_proteomes.txt"
```

| Species | Proteins | Complete | Single-copy | Duplicated | Fragmented | Missing |
|---|---:|---:|---:|---:|---:|---:|
| *C. tigris* | 19,449 | 92.78% | 81.68% | 11.10% | 1.32% | 5.90% |
| *G. shedaoensis* | 19,802 | 89.96% | 79.91% | 10.05% | 1.93% | 8.11% |
| *T. albolabris* | 21,048 | 88.25% | 78.90% | 9.35% | 2.09% | 9.66% |
| *C. viridis* | 18,880 | 88.15% | 75.81% | 12.34% | 1.44% | 10.41% |
| *P. mucrosquamatus* | 20,058 | 87.61% | 77.59% | 10.02% | 4.00% | 8.39% |
| *C. gasperettii* | 26,100 | 85.29% | 76.36% | 8.92% | 3.82% | 10.89% |
| *C. adamanteus* | 21,841 | 76.15% | 67.90% | 8.25% | 9.37% | 14.48% |
| *D. acutus* | 24,402 | 74.88% | 67.20% | 7.68% | 7.58% | 17.54% |

 
Now, let's standardize the fasta headers. The script below will:
 - Process all eight representative proteomes.
 - Assign species-specific protein IDs.
 - Preserve the original protein and gene identifiers in a mapping table.
 - Check for duplicate identifiers across all eight species.
 - Verify that protein sequences and counts remain unchanged.
 - Store the standardized FASTAs in a separate directory without modifying the original files.

```sh
conda activate funannotate

python3 - <<'PY'
from pathlib import Path
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import csv
import re


#####  directories

project = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo")

indir = project / "annotation/proteomes/additional_prot_longest"
outdir = project / "annotation/proteomes/additional_prot_standardized"
mapdir = indir / "mapping"

outdir.mkdir(parents=True, exist_ok=True)


#####  species prefixes

prefixes = {
    "Cerastes_gasperettii": "Cgas",
    "Crotalus_adamanteus": "Cada",
    "Crotalus_tigris": "Ctig",
    "Crotalus_viridis": "Cvir",
    "Deinagkistrodon_acutus": "Dacu",
    "Gloydius_shedaoensis": "Gshe",
    "Protobothrops_mucrosquamatus": "Pmuc",
    "Trimeresurus_albolabris": "Talb"
}


#####  expected representative protein counts

expected_counts = {
    "Cerastes_gasperettii": 26100,
    "Crotalus_adamanteus": 21841,
    "Crotalus_tigris": 19449,
    "Crotalus_viridis": 18880,
    "Deinagkistrodon_acutus": 24402,
    "Gloydius_shedaoensis": 19802,
    "Protobothrops_mucrosquamatus": 20058,
    "Trimeresurus_albolabris": 21048
}


#####  check input files

for species in prefixes:

    fasta = indir / f"{species}.longest.protein.faa"
    mapping = mapdir / f"{species}.protein_to_gene.tsv"

    for path in [fasta, mapping]:

        if not path.is_file() or path.stat().st_size == 0:
            raise SystemExit(f"Missing or empty input: {path}")


#####  output files

mapping_file = outdir / "protein_header_mapping.tsv"
summary_file = outdir / "header_standardization_summary.tsv"

global_ids = {}

total_original = 0
total_standardized = 0
total_sanitized = 0
total_double_underscore = 0
total_sequence_changes = 0


#####  identifier sanitization

def sanitize_id(protein_id):

    # replace consecutive non-alphanumeric characters with one underscore
    clean_id = re.sub(r"[^A-Za-z0-9]+", "_", protein_id).strip("_")

    if not clean_id:
        raise ValueError(f"Empty sanitized ID: {protein_id}")

    return clean_id


#####  process each proteome
# overwrite existing output files without creating backups

with mapping_file.open("w") as mapping_handle, summary_file.open("w") as summary_handle:

    mapping_writer = csv.writer(mapping_handle, delimiter="\t", lineterminator="\n")

    mapping_writer.writerow([
        "Species",
        "Species_prefix",
        "Standardized_ID",
        "Original_protein_ID",
        "Original_gene_ID",
        "Length_aa",
        "Original_header"
    ])

    summary_writer = csv.writer(summary_handle, delimiter="\t", lineterminator="\n")

    summary_writer.writerow([
        "Species",
        "Prefix",
        "Original_proteins",
        "Standardized_proteins",
        "Sanitized_IDs",
        "Duplicate_IDs",
        "Double_underscore_IDs",
        "Sequence_changes",
        "Status"
    ])


    for species, prefix in sorted(prefixes.items()):

        print(f"\n{'=' * 65}")
        print(species)
        print("=" * 65)

        infile = indir / f"{species}.longest.protein.faa"
        outfile = outdir / f"{species}.standardized.protein.faa"
        gene_map_file = mapdir / f"{species}.protein_to_gene.tsv"


        #####  read protein-to-gene mapping

        gene_map = {}

        with gene_map_file.open() as handle:

            reader = csv.DictReader(handle, delimiter="\t")

            for row in reader:

                if row["Mapping_status"] != "PASS":
                    continue

                protein_id = row["Protein_ID"]
                gene_id = row["Gene_ID"]

                if protein_id in gene_map and gene_map[protein_id] != gene_id:
                    raise ValueError(f"Conflicting gene mapping: {protein_id}")

                gene_map[protein_id] = gene_id


        #####  read representative proteins

        records = list(SeqIO.parse(infile, "fasta"))

        if len(records) != expected_counts[species]:
            raise ValueError(f"{species}: expected {expected_counts[species]} proteins, found {len(records)}")

        if len({r.id for r in records}) != len(records):
            raise ValueError(f"Duplicate original IDs: {species}")


        #####  standardize headers

        standardized = []
        mapping_rows = []

        n_sanitized = 0

        for record in records:

            original_id = record.id
            original_header = record.description

            if original_id not in gene_map:
                raise ValueError(f"Missing gene mapping: {original_id}")

            gene_id = gene_map[original_id]

            # replace problematic characters
            clean_id = sanitize_id(original_id)

            if clean_id != original_id:
                n_sanitized += 1

            # add species-specific prefix using a single underscore
            new_id = f"{prefix}_{clean_id}"

            # verify compatibility with funannotate filename parsing
            if "__" in new_id:
                raise ValueError(f"Double underscore detected: {new_id}")

            if not re.fullmatch(r"[A-Za-z0-9]+(?:_[A-Za-z0-9]+)*", new_id):
                raise ValueError(f"Invalid standardized ID: {new_id}")

            # detect identifier collisions across all eight proteomes
            if new_id in global_ids:
                raise ValueError(f"Identifier collision: {new_id}\nPrevious: {global_ids[new_id]}\nCurrent: {original_id}")

            global_ids[new_id] = original_id

            # preserve amino acid sequence
            new_record = SeqRecord(
                record.seq,
                id=new_id,
                name=new_id,
                description=""
            )

            standardized.append(new_record)

            mapping_rows.append([
                species,
                prefix,
                new_id,
                original_id,
                gene_id,
                len(record.seq),
                original_header
            ])


        #####  write standardized FASTA
        # overwrite existing FASTA without creating backups

        SeqIO.write(standardized, outfile, "fasta")


        #####  verify written FASTA

        verified = list(SeqIO.parse(outfile, "fasta"))

        if len(records) != len(verified):
            raise ValueError(f"Protein count mismatch: {species}")

        sequence_changes = sum(
            original.seq != new.seq
            for original, new in zip(records, verified)
        )

        if sequence_changes != 0:
            raise ValueError(f"Sequence changes detected: {species}")

        if [r.id for r in verified] != [r.id for r in standardized]:
            raise ValueError(f"Header verification failed: {species}")

        duplicate_ids = len(verified) - len({r.id for r in verified})

        if duplicate_ids != 0:
            raise ValueError(f"Duplicate standardized IDs: {species}")

        double_underscore_ids = sum("__" in r.id for r in verified)

        if double_underscore_ids != 0:
            raise ValueError(f"Double underscores detected: {species}")

        if not all(re.fullmatch(r"[A-Za-z0-9]+(?:_[A-Za-z0-9]+)*", r.id) for r in verified):
            raise ValueError(f"Invalid standardized identifiers: {species}")


        #####  write mapping and summary

        mapping_writer.writerows(mapping_rows)

        summary_writer.writerow([
            species,
            prefix,
            len(records),
            len(verified),
            n_sanitized,
            duplicate_ids,
            double_underscore_ids,
            sequence_changes,
            "PASS"
        ])

        mapping_handle.flush()
        summary_handle.flush()

        total_original += len(records)
        total_standardized += len(verified)
        total_sanitized += n_sanitized
        total_double_underscore += double_underscore_ids
        total_sequence_changes += sequence_changes


        #####  print species results

        print(f"Original proteins:       {len(records):,}")
        print(f"Standardized proteins:   {len(verified):,}")
        print(f"Sanitized IDs:           {n_sanitized:,}")
        print(f"Duplicate IDs:           {duplicate_ids}")
        print(f"Double underscore IDs:   {double_underscore_ids}")
        print(f"Sequence changes:        {sequence_changes}")
        print("Status:                  PASS")

        print("\nExample standardized headers:")

        for record in verified[:3]:
            print(f">{record.id}")


#####  final validation

assert total_original == total_standardized, "Protein count mismatch"

assert total_standardized == sum(expected_counts.values()), "Unexpected total protein count"

assert len(global_ids) == total_standardized, "Duplicate identifiers detected"

assert total_double_underscore == 0, "Double underscores detected"

assert total_sequence_changes == 0, "Sequence changes detected"

assert all("__" not in protein_id for protein_id in global_ids)

assert all(re.fullmatch(r"[A-Za-z0-9]+(?:_[A-Za-z0-9]+)*", protein_id) for protein_id in global_ids)


#####  final summary

print("\n" + "=" * 65)
print("HEADER STANDARDIZATION SUMMARY")
print("=" * 65)

print(f"Total species:               {len(prefixes)}")
print(f"Original proteins:           {total_original:,}")
print(f"Standardized proteins:       {total_standardized:,}")
print(f"Sanitized identifiers:       {total_sanitized:,}")
print(f"Unique protein identifiers:  {len(global_ids):,}")
print("Duplicate identifiers:       0")
print(f"Double underscore IDs:       {total_double_underscore}")
print(f"Sequence changes:            {total_sequence_changes}")

print(f"\nOutput directory: {outdir}")
print(f"Header mapping:   {mapping_file}")
print(f"Summary table:    {summary_file}")

print("\nHeader standardization completed successfully.")

PY
```

Next, let's get proteins from other snake species. Dr. Dylan DeBaun already created the longest isoform fasta file from these species. Let's just copy them over:
```sh
cp /home/ddebaun/mendel-nas1/funann_leio/snake_proteomes/snakes_6sp.longest_isoform.faa /home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/proteomes
``` 
Now, let's standardize the fasta headers for these species:
```sh
conda activate funannotate

python3 - <<'PY'
from pathlib import Path
from collections import Counter
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import csv
import re


#####  directories

root = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/proteomes")

infile = root / "snakes_6sp.longest_isoform.faa"
outfile = root / "snakes_6sp.standardized.protein.faa"

mapping_file = root / "snakes_6sp.header_mapping.tsv"
summary_file = root / "snakes_6sp.header_standardization_summary.tsv"


#####  species prefixes

prefixes = {
    "Notechis scutatus": "Nscu",
    "Pseudonaja textilis": "Ptex",
    "Thamnophis sirtalis": "Tsir",
    "Pantherophis guttatus": "Pgut",
    "Vipera berus": "Vber",
    "Python bivittatus": "Pbiv"
}


#####  expected protein counts

expected_counts = {
    "Notechis scutatus": 18538,
    "Pseudonaja textilis": 18458,
    "Thamnophis sirtalis": 20250,
    "Pantherophis guttatus": 20903,
    "Vipera berus": 18732,
    "Python bivittatus": 19475
}


#####  read input proteome

if not infile.is_file() or infile.stat().st_size == 0:
    raise SystemExit(f"Missing or empty input: {infile}")

records = list(SeqIO.parse(infile, "fasta"))

print(f"Input FASTA: {infile}")
print(f"Original proteins: {len(records):,}")


#####  standardize headers

standardized = []
mapping_rows = []

counts = Counter()
sanitized_counts = Counter()

global_ids = {}


for record in records:

    original_id = record.id
    original_header = record.description

    # identify species from the terminal bracketed name
    match = re.search(r"\[([^\[\]]+)\]\s*$", original_header)

    if not match:
        raise ValueError(f"Species not found: {original_header}")

    species = match.group(1)

    if species not in prefixes:
        raise ValueError(f"Unexpected species: {species}")

    prefix = prefixes[species]

    # sanitize protein identifier
    # replace consecutive non-alphanumeric characters with one underscore
    clean_id = re.sub(r"[^A-Za-z0-9]+", "_", original_id).strip("_")

    if not clean_id:
        raise ValueError(f"Empty sanitized ID: {original_id}")

    if clean_id != original_id:
        sanitized_counts[species] += 1

    # add species-specific prefix using a single underscore
    new_id = f"{prefix}_{clean_id}"

    # verify compatibility with funannotate filename parsing
    if "__" in new_id:
        raise ValueError(f"Double underscore detected: {new_id}")

    if not re.fullmatch(r"[A-Za-z0-9]+(?:_[A-Za-z0-9]+)*", new_id):
        raise ValueError(f"Invalid standardized ID: {new_id}")

    # check identifier uniqueness
    if new_id in global_ids:
        raise ValueError(f"Identifier collision: {new_id}\nPrevious: {global_ids[new_id]}\nCurrent: {original_id}")

    global_ids[new_id] = original_id

    # preserve amino acid sequence
    new_record = SeqRecord(record.seq, id=new_id, name=new_id, description="")

    standardized.append(new_record)

    mapping_rows.append([
        species,
        prefix,
        new_id,
        original_id,
        len(record.seq),
        original_header
    ])

    counts[species] += 1


#####  validate species composition

if dict(counts) != expected_counts:

    print("\nUnexpected species counts:")

    for species in prefixes:
        print(f"{species:<30} Expected: {expected_counts[species]} Observed: {counts[species]}")

    raise SystemExit("Protein count mismatch")


#####  write standardized FASTA
# overwrite existing output without creating backups

SeqIO.write(standardized, outfile, "fasta")


#####  verify output FASTA

verified = list(SeqIO.parse(outfile, "fasta"))

assert len(verified) == len(records), "Protein count mismatch"
assert len({r.id for r in verified}) == len(verified), "Duplicate identifiers detected"

sequence_changes = sum(
    original.seq != new.seq
    for original, new in zip(records, verified)
)

double_underscore_ids = sum("__" in r.id for r in verified)

assert sequence_changes == 0, "Sequence changes detected"

assert double_underscore_ids == 0, "Double underscores detected"

assert all(re.fullmatch(r"[A-Za-z0-9]+(?:_[A-Za-z0-9]+)*", r.id) for r in verified)

assert [r.id for r in verified] == [r.id for r in standardized]


#####  write header mapping
# overwrite existing mapping table

with mapping_file.open("w") as handle:

    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")

    writer.writerow([
        "Species",
        "Species_prefix",
        "Standardized_ID",
        "Original_protein_ID",
        "Length_aa",
        "Original_header"
    ])

    writer.writerows(mapping_rows)


#####  write summary table
# overwrite existing summary table

with summary_file.open("w") as handle:

    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")

    writer.writerow([
        "Species",
        "Prefix",
        "Original_proteins",
        "Standardized_proteins",
        "Sanitized_IDs",
        "Duplicate_IDs",
        "Double_underscore_IDs",
        "Sequence_changes",
        "Status"
    ])

    for species in sorted(prefixes):

        writer.writerow([
            species.replace(" ", "_"),
            prefixes[species],
            counts[species],
            counts[species],
            sanitized_counts[species],
            0,
            0,
            0,
            "PASS"
        ])


#####  print final summary

print("\n" + "=" * 65)
print("HEADER STANDARDIZATION SUMMARY")
print("=" * 65)

for species in sorted(prefixes):

    print(f"{species:<30} {prefixes[species]:<6} {counts[species]:>8,} proteins")

print("-" * 65)

print(f"Total species:          {len(counts)}")
print(f"Original proteins:      {len(records):,}")
print(f"Standardized proteins:  {len(verified):,}")
print(f"Sanitized IDs:          {sum(sanitized_counts.values()):,}")
print(f"Unique protein IDs:     {len(global_ids):,}")
print("Duplicate IDs:          0")
print(f"Double underscore IDs:  {double_underscore_ids}")
print(f"Sequence changes:       {sequence_changes}")

print("\nExample standardized headers:")

for record in verified[:5]:
    print(f">{record.id}")

print(f"\nStandardized FASTA: {outfile}")
print(f"Header mapping:     {mapping_file}")
print(f"Summary table:      {summary_file}")

print("\nHeader standardization completed successfully.")

PY
```

The output will be:
```sh
Notechis scutatus              Nscu     18,538 proteins
Pantherophis guttatus          Pgut     20,903 proteins
Pseudonaja textilis            Ptex     18,458 proteins
Python bivittatus              Pbiv     19,475 proteins
Thamnophis sirtalis            Tsir     20,250 proteins
Vipera berus                   Vber     18,732 proteins
```

Now, let's concatenate the protein files from all species:
```sh
cd /home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/proteomes

cat snakes_6sp.standardized.protein.faa \
    additional_prot_standardized/*.standardized.protein.faa \
    > snakes_14sp.protein_evidence.faa

ls -lh snakes_14sp.protein_evidence.faa

grep -c '^>' snakes_14sp.protein_evidence.faa
```

Okay, now, let's re-run the funannotate predict step. This uses a bunch of modified parameters. Also, we are using an explicitly new output directory `/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/funannotate_v2`. We are explicitly supplying all the necessary files from the v1 run to this script, including the PASA and StringTie outputs and transcript alignments. This version also takes protein evidence.
```sh
#!/bin/bash
#SBATCH --job-name=funannotate_predict_v2
#SBATCH --nodes=1
#SBATCH --partition=bigmem
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=500G
#SBATCH --time=21-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err


# ===================================================================================================================================================================
# funannotate predict
#
# GlimmerHMM is disabled because the previous run produced 431,192 GlimmerHMM predictions, causing an excessively large EVM input and contributing to an OOM failure
#
# [MODIFICATIONS FROM RUN 1]]
# 1) Disabled SNAP because the previous run produced suspect predictions
# 2) Supplied a RNA bam file to help improve the predictions (running GeneMark-ET mode)
# 3) Supplied protein evidence generated by concatenating RefSeq proteins from other snake species (--protein_evidence)
# 4) Increased the maximum intron length to 500,000 (--max_intronlen)
# ===================================================================================================================================================================

# activate environment
source ~/.bash_profile
conda activate funannotate

set -euo pipefail

# avoid system library conflicts
export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}"

# funannotate databases and external tools
export FUNANNOTATE_DB="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/funannotate_db"
export GENEMARK_PATH="/home/yshin/mendel-nas1/gmes_linux_64/gmes_linux_64_4"
export PATH="${GENEMARK_PATH}:${PATH}"
export EGGNOG_DATA_DIR="/home/yshin/mendel-nas1/eggnog_db"

# temporary directory
export TMPDIR="/tmp/yshin_fun_${SLURM_JOB_ID}"
export TEMP="${TMPDIR}"
export TMP="${TMPDIR}"

mkdir -p "${TMPDIR}"
trap 'rm -rf "${TMPDIR}"' EXIT


### set paths for input and output
# input genome
genome="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/soft_masked/Gloydius_ussuriensis_EarlGrey/Gloydius_ussuriensis_summaryFiles/Gloydius_ussuriensis.softmasked.fasta"

# output directory
outdir="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/funannotate_v2"
mkdir -p ${outdir}

# RNA bam file
rna_bam="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/funannotate/training/hisat2.coordSorted.bam"

# existing transcript evidence
training="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/funannotate/training"

pasa_gff="${training}/funannotate_train.pasa.gff3"
stringtie="${training}/funannotate_train.stringtie.gtf"
transcript_alignments="${training}/transcript.alignments.gff3"

# uniprot-sprot protein evidence
uniprot_sprot="${FUNANNOTATE_DB}/uniprot_sprot.fasta"

# additional snake protein evidence
snake_prot="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/proteomes/snakes_14sp.protein_evidence.faa"

# run funannotate predict
echo
echo "============================================================"
echo "Starting funannotate predict"
echo "GlimmerHMM weight = 0 (disabled)"
echo "SNAP weight = 0 (disabled)"
echo "Disabled because prelim runs produced suspect predictions"
echo "============================================================"
echo

funannotate predict \
    -i "${genome}" \
    -o "${outdir}" \
    --species "Gloydius ussuriensis" \
    --isolate AMNH_21010 \
    --busco_db tetrapoda \
    --organism other \
    --busco_seed_species Taeniopygia_guttata \
    --genemark_mode ET \
    --rna_bam "${rna_bam}" \
    --pasa_gff "${pasa_gff}" \
    --stringtie "${stringtie}" \
    --transcript_alignments "${transcript_alignments}" \
    --protein_evidence "${uniprot_sprot}" "${snake_prot}" \
    --max_intronlen 500000 \
    --p2g_pident 50 \
    --repeats2evm \
    --weights glimmerhmm:0 snap:0 \
    --cpus "${SLURM_CPUS_PER_TASK}"

# print when finished
echo
echo "============================================================"
echo "funannotate predict completed successfully"
echo "End time: $(date)"
echo "============================================================"
``` 

__UPDATE (17 Dec 2026):__ I ran protein BUSCO on the output of the run above, as well as several basic annotation QC checks (e.g., n of predicted genes, mean protein length, etc.) and it seemed like GeneMark was overpredicting the number of genes. So I re-ran the `funannotate predict` step with GeneMark weight set to 0. The output of the script below showed that doing so reduced the number of predicted proteins from 29,623 to 22,226 and mean protein length went up slightly from 412.43 aa to 482.86 aa. In particular, the number of predicted proteins is now more biologically realistic and much closer to the reported values from other viperid assemblies. For your assembly projects, it may be a good idea to test different settings before finalizing the primary structural annotation. Reusing intermediate files can save up a lot of computational cost.
```sh
#!/bin/bash
#SBATCH --job-name=funannotate_predict_v2_no_genemark
#SBATCH --nodes=1
#SBATCH --partition=compute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=350G
#SBATCH --time=21-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err


# ===================================================================================================================================================================
# funannotate predict v2 - GeneMark exclusion test
#
# [MODIFICATIONS FROM RUN 1]
# 1) Disabled GlimmerHMM because the previous run produced 431,192 predictions
# 2) Disabled SNAP because the previous run produced suspect predictions
# 3) Supplied RNA BAM evidence
# 4) Supplied protein evidence generated by concatenating RefSeq proteins from other snake species
# 5) Increased the maximum intron length to 500,000
# 6) Lowered the protein alignment threshold to 50
#
# [MODIFICATIONS FROM RUN 2]
# 1) Disabled GeneMark because retrospective gene-level QC indicated poor structural and evolutionary consistency
#    among gene models strongly supported only by GeneMark
# 2) Reused existing AUGUSTUS predictions to avoid repeating AUGUSTUS training and prediction
# 3) Reused existing protein alignments to avoid repeating DIAMOND and Exonerate
# 4) Retained all other prediction parameters and EVM weights
#
# [PURPOSE]
# Assess whether excluding GeneMark improves structural annotation quality without substantially reducing completeness
# ===================================================================================================================================================================


# activate environment
source ~/.bash_profile
conda activate funannotate

set -euo pipefail

# avoid system library conflicts
export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}"

# funannotate databases and external tools
export FUNANNOTATE_DB="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/funannotate_db"
export GENEMARK_PATH="/home/yshin/mendel-nas1/gmes_linux_64/gmes_linux_64_4"
export PATH="${GENEMARK_PATH}:${PATH}"
export EGGNOG_DATA_DIR="/home/yshin/mendel-nas1/eggnog_db"

# temporary directory
export TMPDIR="/tmp/yshin_fun_${SLURM_JOB_ID}"
export TEMP="${TMPDIR}"
export TMP="${TMPDIR}"

mkdir -p "${TMPDIR}"
trap 'rm -rf "${TMPDIR}"' EXIT


### set paths for input and output

# project directory
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"

# input genome
genome="${PROJECT}/annotation/soft_masked/Gloydius_ussuriensis_EarlGrey/Gloydius_ussuriensis_summaryFiles/Gloydius_ussuriensis.softmasked.fasta"

# previous funannotate v2 results
baseline="${PROJECT}/annotation/funannotate_v2"
baseline_misc="${baseline}/predict_misc"

# output directory for GeneMark exclusion test
outdir="${PROJECT}/annotation/funannotate_v2_no_genemark"

# RNA bam file
rna_bam="${PROJECT}/annotation/funannotate/training/hisat2.coordSorted.bam"

# existing transcript evidence
training="${PROJECT}/annotation/funannotate/training"

pasa_gff="${training}/funannotate_train.pasa.gff3"
stringtie="${training}/funannotate_train.stringtie.gtf"
transcript_alignments="${training}/transcript.alignments.gff3"

# uniprot-sprot protein evidence
uniprot_sprot="${FUNANNOTATE_DB}/uniprot_sprot.fasta"

# additional snake protein evidence
snake_prot="${PROJECT}/annotation/proteomes/snakes_14sp.protein_evidence.faa"

# precomputed AUGUSTUS predictions
augustus_gff="${baseline_misc}/augustus.gff3"

# precomputed protein alignments
protein_alignments="${baseline_misc}/protein_alignments.gff3"


#####  sanity check == check input files

echo
echo "============================================================"
echo "Checking input files"
echo "============================================================"

for FILE in \
    "${genome}" \
    "${rna_bam}" \
    "${pasa_gff}" \
    "${stringtie}" \
    "${transcript_alignments}" \
    "${uniprot_sprot}" \
    "${snake_prot}" \
    "${augustus_gff}" \
    "${protein_alignments}"
do

    if [[ ! -s "${FILE}" || ! -r "${FILE}" ]]; then

        echo "ERROR: Missing, empty or unreadable input file"
        echo "${FILE}"

        exit 1

    fi

    ls -lh "${FILE}"

done

echo
echo "All input files passed sanity checks"


#####  check existing AUGUSTUS predictions

echo
echo "============================================================"
echo "Checking precomputed AUGUSTUS predictions"
echo "============================================================"

N_AUGUSTUS=$(awk -F '\t' '$3=="gene" {n++} END {print n+0}' "${augustus_gff}")

echo "AUGUSTUS predictions: ${N_AUGUSTUS}"
echo "Expected predictions: 25012"

if [[ "${N_AUGUSTUS}" -ne 25012 ]]; then

    echo "ERROR: Unexpected number of AUGUSTUS predictions"

    exit 1

fi


#####  check baseline prediction files

echo
echo "============================================================"
echo "Original EVM input models"
echo "============================================================"

awk -F '\t' '
    !/^#/ && $3=="gene" {
        count[$2]++
    }
    END {
        for (source in count)
            printf "%-25s %d\n", source, count[source]
    }
' "${baseline_misc}/gene_predictions.gff3" | sort

echo
echo "Original EVM weights:"
cat "${baseline_misc}/weights.evm.txt"


#####  check output directory

# use a clean output directory to prevent reuse of
# previous GeneMark predictions or EVM results

if [[ -e "${outdir}" ]]; then

    echo "ERROR: Output directory already exists"
    echo "${outdir}"
    echo
    echo "Inspect or archive the existing directory before resubmitting."

    exit 1

fi

mkdir -p "${outdir}"


#####  run funannotate predict

echo
echo "============================================================"
echo "Starting funannotate predict v2 - GeneMark exclusion test"
echo "============================================================"

echo "GlimmerHMM weight = 0 (disabled)"
echo "SNAP weight = 0 (disabled)"
echo "GeneMark weight = 0 (disabled)"
echo "AUGUSTUS weight = 1"
echo "AUGUSTUS HiQ weight = 2"
echo "PASA weight = 6"

echo
echo "Reusing existing AUGUSTUS predictions:"
echo "${augustus_gff}"

echo
echo "Reusing existing protein alignments:"
echo "${protein_alignments}"

echo
echo "Baseline directory:"
echo "${baseline}"

echo
echo "Output directory:"
echo "${outdir}"

echo
echo "Start time: $(date)"
echo


funannotate predict \
    -i "${genome}" \
    -o "${outdir}" \
    --species "Gloydius ussuriensis" \
    --isolate AMNH_21010 \
    --busco_db tetrapoda \
    --organism other \
    --busco_seed_species Taeniopygia_guttata \
    --rna_bam "${rna_bam}" \
    --pasa_gff "${pasa_gff}" \
    --stringtie "${stringtie}" \
    --transcript_alignments "${transcript_alignments}" \
    --protein_evidence "${uniprot_sprot}" "${snake_prot}" \
    --protein_alignments "${protein_alignments}" \
    --augustus_gff "${augustus_gff}" \
    --max_intronlen 500000 \
    --p2g_pident 50 \
    --repeats2evm \
    --weights glimmerhmm:0 snap:0 genemark:0 \
    --cpus "${SLURM_CPUS_PER_TASK}"


#####  verify GeneMark exclusion

echo
echo "============================================================"
echo "Verifying EVM input models"
echo "============================================================"

NEW_PREDICTIONS="${outdir}/predict_misc/gene_predictions.gff3"
NEW_WEIGHTS="${outdir}/predict_misc/weights.evm.txt"

if [[ ! -s "${NEW_PREDICTIONS}" || ! -s "${NEW_WEIGHTS}" ]]; then

    echo "ERROR: Missing EVM input files"

    exit 1

fi

awk -F '\t' '
    !/^#/ && $3=="gene" {
        count[$2]++
    }
    END {
        for (source in count)
            printf "%-25s %d\n", source, count[source]
    }
' "${NEW_PREDICTIONS}" | sort

echo
echo "Revised EVM weights:"
cat "${NEW_WEIGHTS}"


# check whether GeneMark predictions were excluded

N_GENEMARK=$(awk -F '\t' '$2=="GeneMark" && $3=="gene" {n++} END {print n+0}' "${NEW_PREDICTIONS}")

echo
echo "GeneMark models supplied to EVM: ${N_GENEMARK}"

if [[ "${N_GENEMARK}" -ne 0 ]]; then

    echo "ERROR: GeneMark predictions remain in EVM input"

    exit 1

fi

if awk '$2=="GeneMark" && $3>0 {found=1} END {exit !found}' "${NEW_WEIGHTS}"; then

    echo "ERROR: GeneMark retained a positive EVM weight"

    exit 1

fi

echo "GeneMark exclusion verified"


#####  compare EVM predictor counts

echo
echo "============================================================"
echo "Comparing retained predictor counts"
echo "============================================================"

for SOURCE in Augustus HiQ pasa; do

    OLD_COUNT=$(awk -F '\t' -v source="${SOURCE}" '
        $2==source && $3=="gene" {n++}
        END {print n+0}
    ' "${baseline_misc}/gene_predictions.gff3")

    NEW_COUNT=$(awk -F '\t' -v source="${SOURCE}" '
        $2==source && $3=="gene" {n++}
        END {print n+0}
    ' "${NEW_PREDICTIONS}")

    printf "%-15s Original: %8d  Revised: %8d\n" "${SOURCE}" "${OLD_COUNT}" "${NEW_COUNT}"

    if [[ "${OLD_COUNT}" -ne "${NEW_COUNT}" ]]; then

        echo "WARNING: Predictor counts differ for ${SOURCE}"

    fi

done


#####  verify final annotation outputs

echo
echo "============================================================"
echo "Checking final annotation outputs"
echo "============================================================"

RESULTS="${outdir}/predict_results"
PREFIX="Gloydius_ussuriensis_AMNH_21010"

for FILE in \
    "${RESULTS}/${PREFIX}.gff3" \
    "${RESULTS}/${PREFIX}.proteins.fa" \
    "${RESULTS}/${PREFIX}.cds-transcripts.fa" \
    "${RESULTS}/${PREFIX}.stats.json"
do

    if [[ ! -s "${FILE}" ]]; then

        echo "ERROR: Missing or empty annotation output"
        echo "${FILE}"

        exit 1

    fi

    ls -lh "${FILE}"

done


#####  compare protein counts

OLD_PROTEINS=$(grep -c '^>' "${baseline}/predict_results/${PREFIX}.proteins.fa")

NEW_PROTEINS=$(grep -c '^>' "${RESULTS}/${PREFIX}.proteins.fa")

echo
echo "============================================================"
echo "Comparison of predicted protein counts"
echo "============================================================"

echo "Original Funannotate v2: ${OLD_PROTEINS}"
echo "Revised Funannotate v2: ${NEW_PROTEINS}"
echo "Difference: $((NEW_PROTEINS - OLD_PROTEINS))"

awk -v old="${OLD_PROTEINS}" -v new="${NEW_PROTEINS}" '
    BEGIN {
        printf "Percentage change: %.2f%%\n", 100*(new-old)/old
    }
'


#####  print final annotation statistics

echo
echo "============================================================"
echo "Final structural annotation statistics"
echo "============================================================"

python -m json.tool "${RESULTS}/${PREFIX}.stats.json"


#####  print validation summary

echo
echo "============================================================"
echo "Annotation validation summary"
echo "============================================================"

if [[ -s "${RESULTS}/${PREFIX}.error.summary.txt" ]]; then

    cat "${RESULTS}/${PREFIX}.error.summary.txt"

else

    echo "No nonempty validation summary found"

fi


#####  mark successful completion

touch "${outdir}/.completed"


#####  print when finished

echo
echo "============================================================"
echo "funannotate predict v2 - GeneMark exclusion test completed successfully"
echo "End time: $(date)"
echo "============================================================"
```


Run protein busco using compleasm, using the output from the "no GeneMark" run:
```sh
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
```

Check the outputs:
```sh
# 1. define output directory
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
OUTDIR="${PROJECT}/annotation/annotation_qc/funannotate_v2_no_genemark/compleasm"

# 2. inspect raw Compleasm results
cat "${OUTDIR}/Gloydius_ussuriensis_funannotate_v2_no_genemark/summary.txt"

# 3. print consolidated summary
column -t -s $'\t' "${OUTDIR}/compleasm_proteome_summary.tsv"
```

The result will show that our updated G. ussuriensis proteome has 88.36% BUSCO completeness, with 78.41% single-copy BUSCOs and 9.95% duplicated BUSCOs.

Let's also use OMARk to assess our proteome. OMARk evaluates the entire predicted proteome rather than just conserved marker genes.

Let's create a new conda environment and install OMARk and OMAmer:
```sh
# 1. create conda environment
conda create -n omark \
    -c conda-forge \
    -c bioconda \
    --strict-channel-priority \
    python=3.11 omark=0.5.0 omamer=2.1.0 -y


# 2. activate environment
conda activate omark

# 3. verify installation
command -v omark
command -v omamer

conda list | grep -Ei 'omark|omamer'

# 4. inspect available commands
omark --help
omamer search --help
```

...also download the OMAmer LUCA DB:
```sh
# 1. define database directory
DBDIR="/home/yshin/mendel-nas1/omark_db/May2026"
mkdir -p "${DBDIR}"

# 2. download LUCA database
cd "${DBDIR}"

wget -c "https://zenodo.org/records/20814376/files/LUCA.h5?download=1" \
    -O LUCA.h5

# 3. verify downloaded file
ls -lh LUCA.h5

# 4. verify database integrity
echo "87a322a0a6381a8de0b539d62e277054  LUCA.h5" | md5sum -c -

# 5. record database release
printf "Database\tLUCA.h5\nOMA_release\tMay2026\nOMAmer_build_version\t2.1.0\nDOI\t10.5281/zenodo.20814376\n" \
    > database_info.tsv

# 6. initialize taxonomy database if needed
conda activate omark
python -c "from ete3 import NCBITaxa; NCBITaxa()"
```

Then, run OMARk on the "no GeneMark" run output:
```sh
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
# annotation: funannotate predict v2 without GeneMark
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
```

Inspect the results when finished:
```sh
# 1. define output directory
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
OUTDIR="${PROJECT}/annotation/annotation_qc/funannotate_v2_no_genemark/omark"
RESULTS="${OUTDIR}/Gloydius_ussuriensis_funannotate_v2_no_genemark"

# 2. inspect OMArk detailed summary
cat "${RESULTS}"/*_detailed_summary.txt

# 3. inspect machine-readable summary
cat "${RESULTS}"/*.sum
```

The OMARk outputs will tell us that the OMARk completeness is 94.39 % (89.57% single copy and 4.82% duplicated), based on Colubroidea as a reference clade. The "species composition" output will also tell us that the "main species" is the Crotalinae, with the number of associated query proteins at 18,462 (83.06%). 

Based on both our protein BUSCO and OMARk outputs, we have sufficient evidence to move forward to the `update` step. First, run the script below to copy over the files that need to be supplied to `funannotate update`:
```sh
# 1. define directories
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
OLD="${PROJECT}/annotation/funannotate/training"
NEW="${PROJECT}/annotation/funannotate_v2_no_genemark/training"
PASADB="Gloydius_ussuriensis_AMNH_21010_pasa"

mkdir -p "${NEW}/normalize" "${NEW}/pasa"

# 2. copy RNA-seq and transcript evidence
cp -vL --reflink=auto --sparse=always \
    "${OLD}/left.fq.gz" \
    "${OLD}/right.fq.gz" \
    "${OLD}/funannotate_train.trinity-GG.fasta" \
    "${OLD}/funannotate_train.stringtie.gtf" \
    "${OLD}/funannotate_train.coordSorted.bam" \
    "${OLD}/funannotate_train.transcripts.gff3" \
    "${NEW}/"

# 3. copy normalized RNA-seq reads
cp -vL --reflink=auto --sparse=always \
    "${OLD}/normalize/left.norm.fq" \
    "${OLD}/normalize/right.norm.fq" \
    "${NEW}/normalize/"

# 4. copy PASA SQLite database
cp -v --reflink=auto --sparse=always \
    "${OLD}/pasa/${PASADB}" \
    "${NEW}/pasa/"

# 5. create updated PASA configuration
sed "s|^DATABASE=.*|DATABASE=${NEW}/pasa/${PASADB}|" \
    "${OLD}/pasa/alignAssembly.txt" \
    > "${NEW}/pasa/alignAssembly.txt"

# 6. inspect copied files
ls -lh "${NEW}"
ls -lh "${NEW}/normalize"
ls -lh "${NEW}/pasa"

grep '^DATABASE=' "${NEW}/pasa/alignAssembly.txt"
```

```sh
#!/bin/bash
#SBATCH --job-name=funannotate_update_no_genemark
#SBATCH --nodes=1
#SBATCH --partition=compute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=300G
#SBATCH --time=300:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err

# activate environment and set up analyses
source ~/.bash_profile
conda activate funannotate
set -euo pipefail

# avoid system library conflicts
export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}"

# funannotate databases and external tools
export FUNANNOTATE_DB="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/funannotate_db"
export EGGNOG_DATA_DIR="/home/yshin/mendel-nas1/eggnog_db"

# use a short temporary directory and clean it up on exit
export TMPDIR="/tmp/yshin_fun_${SLURM_JOB_ID}"
export TEMP="$TMPDIR"
export TMP="$TMPDIR"
mkdir -p "$TMPDIR"

trap 'rm -rf "$TMPDIR"' EXIT

# output directory for funannotate results
outdir="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/funannotate_v2_no_genemark"

# run funannotate update
funannotate update \
    -i "${outdir}" \
    --left "${outdir}/training/left.fq.gz" \
    --right "${outdir}/training/right.fq.gz" \
    --left_norm "${outdir}/training/normalize/left.norm.fq" \
    --right_norm "${outdir}/training/normalize/right.norm.fq" \
    --trinity "${outdir}/training/funannotate_train.trinity-GG.fasta" \
    --pasa_config "${outdir}/training/pasa/alignAssembly.txt" \
    --cpus "${SLURM_CPUS_PER_TASK}"
``` 