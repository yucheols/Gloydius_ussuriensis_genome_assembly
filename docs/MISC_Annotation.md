## Miscellaneous notes for funannotate gene prediction
After running funannotate from top to bottom, I realized some potential mistakes I've made in my initial run. For example, SNAP used in the "predict" step predicted biologically unrealistic number of proteins, and I also realized that I ran GeneMark with 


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
```sh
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
```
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
```sh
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
```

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

...Also let's get proteins from other snake species. Dylan already created the longest isoform fasta file from these species. Let's just copy them over:
```sh
cp /home/ddebaun/mendel-nas1/funann_leio/snake_proteomes/snakes_6sp.longest_isoform.faa /home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/proteomes
``` 