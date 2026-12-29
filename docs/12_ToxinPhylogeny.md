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
| **Combined dataset before QC** | **192** | **236** |

For now, we will maintain the original toxin identifiers created by `ToxCodAn-Genome` (e.g., PLA2-2, SVMP-1). Below are our input files on Mendel:
| File | Purpose |
|---|---|
| `PLA2_references.fasta` | 187 reference sequences |
| `SVMP_references.fasta` | 219 reference sequences |
| `core_candidates.pep.fasta` | Previously curated protein annotations |
| `step5_4_eligibility.tsv` | Phylogenetic analyses eligibility decisions made during [toxin gene data prep](https://github.com/yucheols/Gloydius_ussuriensis_genome_assembly/blob/main/docs/10_ToxinGeneAnalysesPrep.md#10-preparation-for-toxin-gene-analyses) step |