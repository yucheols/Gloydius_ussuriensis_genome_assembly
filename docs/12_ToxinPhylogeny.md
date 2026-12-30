## 12) Toxin gene phylogeny
We will examine the relationships among group II phospholipase A2 (PLA2) and snake venom metalloproteinase (SVMP) homologs in two separate gene trees. We will use the shared inventory and [comparative scope](10_ToxinGeneAnalysesPrep.md#comparative-scope) we decided on during our data preparation step. Our main question is whether the relationships among homologs agree with their relative positions in the corresponding genomic regions.

### Comparative dataset
We will use the compiled SVMP and PLA2 amino acid sequences provided in the supplementary data of [Mochales-Riaño et al. (2025)](https://gigadb.org/dataset/102647). I also obtained additional *Gloydius* SVMP and PLA2 amino acid sequences from [Casewell et al. (2011)](https://academic.oup.com/mbe/article/28/9/2637/1012429) and [Park et al. (2026)](https://europepmc.org/api/getPdf?pmcid=PMC13079722). 

For the sequences used in Mochales-Riaño et al. (2025), I directly extracted the SVMP and PLA2 amino acid sequences from the supplementary data files and converted them to .fasta files. For the sequences used in Casewell et al. (2011) and Park et al. (2026), I downloaded individual peptide fasta files from GenBank, imported them into Geneious Prime, put them together into a sequence list, standardized the fasta headers, and exported them. 

Before adding our G. ussuriensis sequences to this dataset, let's merge these sequence files. Run the below script locally:
```sh
python3 - <<'PY'

from pathlib import Path
from collections import Counter

# 1. define directories
root = Path.home() / "Gloydius_ussuriensis_genome_assembly/inputs/toxin_phylo"
extra = root / "additional_fastas/geneious_export"
out = root / "merged_references"

out.mkdir(exist_ok=True)

# 2. merge sequences separately by gene family
for family in ("PLA2", "SVMP"):

    ref = root / f"Mochales_Riano_{family}.fasta"
    add = extra / f"Gloydius_additional_{family}s_standardized.fasta"

    # read files and normalize line endings
    parts = [p.read_text(encoding="utf-8-sig").rstrip("\n") for p in (ref, add)]

    if not all(part.startswith(">") for part in parts):
        raise ValueError(f"{family} input is empty or missing its FASTA header")

    merged = "\n".join(parts) + "\n"

    # 3. check for duplicate sequence identifiers
    ids = [line[1:].split()[0] for line in merged.splitlines() if line.startswith(">")]

    duplicates = [key for key, n in Counter(ids).items() if n > 1]

    if duplicates:
        raise ValueError(f"Duplicate {family} IDs: {duplicates}")

    # 4. export merged FASTA
    dest = out / f"{family}_references.fasta"

    dest.write_bytes(merged.encode("utf-8"))

    print(f"{dest.name}   {len(ids)} records")

PY
```

The expected output is:
```sh
PLA2_references.fasta   187 records
SVMP_references.fasta   219 records
```
... and the merged files are placed in `inputs/toxin_phylo/merged_references` directory. Now, scp these files to Mendel and place them in `G_ussuriensis_Chromo/toxin_phylo` directory:
```sh
# from the local inputs/toxin_phylo/merged_references directory
scp * yshin@mendel.sdmz.amnh.org:/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/toxin_phylo
```

### Extract and add curated G. ussuriensis sequences
Now, let's add the curated SVMP and PLA2 loci annotated in our G. ussuriensis reference genome. Below is the expected sequence counts based on our compiled comparative dataset and curated toxins list.
| Dataset | PLA2 | SVMP |
|---|---:|---:|
| Mochales-Riaño et al. (2025) | 184 | 207 |
| Additional *Gloydius* references | 3 | 12 |
| Our curated genomic candidates | 5 | 17 |
| **Combined dataset** | **192** | **236** |

For now, we will maintain the original toxin identifiers created by `ToxCodAn-Genome` (e.g., PLA2-2, SVMP-1). Below are our input files on Mendel:
| File | Purpose |
|---|---|
| `PLA2_references.fasta` | 187 reference sequences |
| `SVMP_references.fasta` | 219 reference sequences |
| `core_candidates.pep.fasta` | Previously curated protein annotations |
| `step5_4_eligibility.tsv` | Phylogenetic analyses eligibility decisions made during [toxin gene data prep](https://github.com/yucheols/Gloydius_ussuriensis_genome_assembly/blob/main/docs/10_ToxinGeneAnalysesPrep.md#10-preparation-for-toxin-gene-analyses) step |

Run the script below on Mendel to merge all the necessary sequence files:
```sh
# 0. activate conda environment
conda activate funannotate

python - <<'PY'

from pathlib import Path
import csv

# 1. define directories and input files
project = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo")

syn = project / "synteny/toxin_microsynteny_v2"
work = project / "toxin_phylo"
out = work / "03_combined"

pep = syn / "00_reference/G_ussuriensis/core_candidates.pep.fasta"
table = syn / "05_classification/step5_4_eligibility.tsv"


# 2. define FASTA reader
def fasta(path):

    text = path.read_text(encoding="utf-8-sig").strip()

    if not text.startswith(">"):
        raise ValueError(f"Invalid FASTA: {path}")

    records = {}

    for block in text[1:].split("\n>"):

        header, _, body = block.partition("\n")
        key = header.split()[0] if header.strip() else ""
        seq = "".join(body.split())

        if not key or not seq or key in records:
            raise ValueError(f"Empty or duplicate record in {path.name}: {key}")

        records[key] = seq

    return text + "\n", records


# 3. read phylogenetic eligibility decisions from Document 10
with table.open(encoding="utf-8-sig", newline="") as f:

    reader = csv.DictReader(f, delimiter="\t")

    required = {"species", "family", "tree_use", "source_id", "locus_id"}

    if not required.issubset(reader.fieldnames or []):
        raise ValueError("Use the full Step 5.4 table on Mendel, including tree_use")

    rows = [r for r in reader if r["species"] == "G_ussuriensis" and r["tree_use"] == "candidate"]


# 4. read curated protein annotations
_, proteins = fasta(pep)

expected = {
    "PLA2": (187, {2, 3, 5, 6, 7}),
    "SVMP": (219, set(range(1, 21)) - {6, 16, 17})
}

files = {}
manifest = ["family\torigin\tsource_id\tfasta_id"]
summary = []


# 5. check identifiers and combine records separately by family
for family, (nref, numbers) in expected.items():

    raw, refs = fasta(work / f"{family}_references.fasta")

    selected = [r for r in rows if r["family"] == family]

    ids = {r["source_id"]: r["locus_id"] for r in selected}

    wanted = {f"{family}-{i}" for i in numbers}

    if len(refs) != nref:
        raise ValueError(f"{family}: expected {nref} references, found {len(refs)}")

    if len(selected) != len(wanted) or set(ids) != wanted:
        raise ValueError(f"{family}: check Step 5.4 rows. IDs differing from plan: {sorted(set(ids) ^ wanted)}")

    if wanted - proteins.keys():
        raise ValueError(f"Missing peptide IDs: {sorted(wanted - proteins.keys())}")

    manifest.extend(f"{family}\treference\t{k}\t{k}" for k in refs)

    added = ""

    for i in sorted(numbers):

        key = f"{family}-{i}"
        locus = ids[key]

        if locus != f"G_ussuriensis__{key}" or locus in refs:
            raise ValueError(f"Unexpected or repeated locus ID: {locus}")

        added += f">{locus}\n{proteins[key]}\n"

        manifest.append(f"{family}\tG_ussuriensis_genome\t{key}\t{locus}")

    files[f"G_ussuriensis_{family}.fasta"] = added
    files[f"{family}_combined.fasta"] = raw + added

    summary.append(f"{family}: {len(refs)} + {len(ids)} = {len(refs) + len(ids)} records")


# 6. export FASTA files and sequence inventory
files["sequence_manifest.tsv"] = "\n".join(manifest) + "\n"

out.mkdir(exist_ok=True)

for name, data in files.items():

    path = out / name

    if path.exists() and path.read_bytes() != data.encode():
        raise FileExistsError(f"Existing output differs: {path}")

for name, data in files.items():

    path = out / name

    if not path.exists():

        with path.open("xb") as f:
            f.write(data.encode())


# 7. print summary
print(*summary, sep="\n")
print("PLA2-5 and PLA2-6 identical:", proteins["PLA2-5"] == proteins["PLA2-6"])
print("Manifest rows:", len(manifest) - 1)
print("Output:", out)

PY
```

The output should look like this:
```sh
PLA2: 187 + 5 = 192 records
SVMP: 219 + 17 = 236 records
PLA2-5 and PLA2-6 identical: True
Manifest rows: 428
```

### Multiple sequence alignment
We will use `mafft` for multiple protein sequence alignment. The script below uses a simple `for` loop to align sequences for each toxin gene family we are interested in:
```sh
#!/bin/bash
#SBATCH --job-name=toxin_prot_mafft
#SBATCH --nodes=1
#SBATCH --partition=compute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err

# activate conda env
source ~/.bash_profile 
conda activate mafft 
set -euo pipefail

# set paths
ROOT=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/toxin_phylo
OUT="$ROOT/04_mafft/$SLURM_JOB_ID"

mkdir -p "$OUT"
echo "Output directory $OUT"

mafft --version 2>&1
printf 'family\trecords\tcolumns\n' > "$OUT/summary.tsv"

# run mafft on each toxin family
for family in PLA2 SVMP; do
    input="$ROOT/03_combined/${family}_combined.fasta"
    aln="$OUT/${family}_aligned.fasta"
    log="$OUT/${family}.mafft.log"

    echo "Aligning $family"
    mafft --amino --auto --anysymbol --inputorder \
        --thread "$SLURM_CPUS_PER_TASK" --threadit 0 \
        "$input" > "$aln.part" 2> "$log" || { tail -n 20 "$log" >&2; exit 1; }

    # confirm that MAFFT returned every ID in order and all rows have equal width.
    awk -v family="$family" '
        NR == FNR { if (/^>/) id[++n] = $1; next }
        /^>/ { if ($1 != id[++m]) bad = 1; next }
        { width[m] += length($0) }
        END {
            for (i = 1; i <= m; i++) if (width[i] != width[1]) bad = 1
            if (bad || m != n || !width[1]) {
                print family, "unexpected alignment output" > "/dev/stderr"
                exit 1
            }
            print family, m, width[1]
        }
    ' OFS='\t' "$input" "$aln.part" >> "$OUT/summary.tsv"
    mv "$aln.part" "$aln"
done

cat "$OUT/summary.tsv"
```

Here are the flags we are supplying to `mafft`
- `--amino`: Explicitly tells `mafft` that the input sequences are amino acids
- `--auto`: Automatically selects an alignment algorithm based on dataset size
- `--inputorder`: Preserves the original sequence order in the output FASTA file

### Alignment inspection
`mafft` run on Mendel will take less than 30 seconds to run. Inspect the alignment once the job finishes running:
```sh
# 1. define directories
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
MAFFT="${PROJECT}/toxin_phylo/04_mafft"

# 2. identify the latest job
JOBID=$(ls -1 "${MAFFT}" | grep -E '^[0-9]+$' | sort -n | tail -1)
OUT="${MAFFT}/${JOBID}"

echo "Job ID: ${JOBID}"

# 3. check output files
ls -lh "${OUT}"

# 4. retrieve alignment summary
cat "${OUT}/summary.tsv"

# 5. identify alignment strategies selected by MAFFT
for FAMILY in PLA2 SVMP; do

    echo
    echo "===== ${FAMILY} ====="

    grep -A 2 'Strategy:' "${OUT}/${FAMILY}.mafft.log"

done
```
This will tell us that PLA2 dataset was aligned using the L-INS-i algorithm with iterative refinement, and SVMP dataset was aligned with the FFT-NS-i algorithm with iterative refinement.

Next, we will scp the alignments to a local directory (`inputs/toxin_phylo/alignments`) and visually inspect them on Geneious Prime.
![alt text](/docs/etc/svmp_aln.png)

Both SVMP and PLA2 alignments will show that the alignments have substantial regions of consistently high coverage (blue chunk), and the low-coverage regions appear predominantly concentrated at the termini. This pattern is consistent with the substantial structural variation expected among toxin homologs. We will conduct phylogenetic analyses using untrimmed alignments.

### Maximum-likelihood phylogenetic analyses
Run this for SVMP:
```sh
#!/bin/bash
#SBATCH --job-name=SVMP_iqtree3
#SBATCH --nodes=1
#SBATCH --partition=compute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err

# activate conda env
source ~/.bash_profile
conda activate iqtree3
set -euo pipefail

# set paths
ROOT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/toxin_phylo"
MAFFT_ID=13264542

IN="$ROOT/04_mafft/$MAFFT_ID"
OUT="$ROOT/05_iqtree3/$MAFFT_ID"
mkdir -p "$OUT"

# run iqtree3 on the SVMP alignment
iqtree -s "$IN/SVMP_aligned.fasta" -st AA -m MFP \
   -B 1000 --alrt 1000 --keep-ident --seed 12345 \
   -T "$SLURM_CPUS_PER_TASK" --prefix "$OUT/SVMP"
```

... and run this for PLA2:
```sh
#!/bin/bash
#SBATCH --job-name=PLA2_iqtree3
#SBATCH --nodes=1
#SBATCH --partition=compute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err

# activate conda env
source ~/.bash_profile
conda activate iqtree3
set -euo pipefail

# set paths
ROOT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/toxin_phylo"
MAFFT_ID=13264542

IN="$ROOT/04_mafft/$MAFFT_ID"
OUT="$ROOT/05_iqtree3/$MAFFT_ID"
mkdir -p "$OUT"

# run iqtree3 on the PLA2 alignment
iqtree -s "$IN/PLA2_aligned.fasta" -st AA -m MFP \
   -B 1000 --alrt 1000 --keep-ident --seed 12345 \
   -T "$SLURM_CPUS_PER_TASK" --prefix "$OUT/PLA2"
```

Here's the breakdown of the flags used, as per iqtree documentation and user manual:
- `-st`: Specify sequence type as either of DNA, AA, BIN, MORPH, CODON or NT2AA for DNA, amino-acid, binary, morphological, codon or DNA-to-AA-translated sequences
- `-m MFP`: Extended model selection followed by tree inference
- `-B`: Replicates for ultrafast bootstrap (>=1000)
- `--alrt`: Specify number of replicates to compute SH-aLRT (Shimodaira–Hasegawa-like approximate likelihood ratio test)
- `--keep-ident`: Keep identical sequences in the alignment
- `--seed`: Random seed number 
- `-T`: Number of cores/threads or AUTO-detect 

Once the analyses finish, we can scp the output files and plot them locally. Below are some of the essential & useful files:
| File | Purpose |
|---|---|
| `.treefile` | Maximum-likelihood tree with SH-aLRT and ultrafast bootstrap support |
| `.iqtree` | Best-fitting substitution model, likelihood and analysis summary |
| `.log` | Complete execution log |
| `.contree` | Bootstrap consensus tree |

```sh
cd /home/yshin/Gloydius_ussuriensis_genome_assembly/outputs/toxin_phylo
scp yshin@mendel.sdmz.amnh.org:/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/toxin_phylo/05_iqtree3/13264542/*.treefile .
scp yshin@mendel.sdmz.amnh.org:/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/toxin_phylo/05_iqtree3/13264542/*.iqtree .
scp yshin@mendel.sdmz.amnh.org:/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/toxin_phylo/05_iqtree3/13264542/*.log .
scp yshin@mendel.sdmz.amnh.org:/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/toxin_phylo/05_iqtree3/13264542/*.contree .
```