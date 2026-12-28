## 11) Toxin gene microsynteny

### SVMP
#### Step 1: Finalize reference annotations
Pending completion of funannotate annotation

#### Step 2: Establish comparative SVMP genomic boundaries
We previously identified STC1 and DOCK5 as conserved flanking genes across all four eligible reference assemblies. We will use these two genes to define the provisional boundaries of our comparative maps. Using G. ussuriensis as the reference orientation, we will display STC1 on the left and DOCK5 on the right for all four species. The original genomic coordinates will be preserved.

The script below will be used to define the genomic region that we will display in the SVMP microsynteny figure for each species.
```sh
# 0. activate conda env
conda activate funannotate

# 1. establish provisional comparative SVMP intervals
python - <<'PY'

import csv
from collections import defaultdict
from pathlib import Path

root = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/toxin_microsynteny_v2")

src = root / "05_classification"

out = root / "06_microsynteny/step11_2_svmp_intervals_provisional.tsv"


def read(name):

    with (src / name).open(newline="") as f:
        return [r for r in csv.DictReader(f, delimiter="\t") if r["family"] == "SVMP"]


# 1. count distinct included loci per chromosome
loci = defaultdict(set)

for r in read("step5_4_eligibility.tsv"):

    if r["map_use"] != "include":
        continue

    chrom = r["accession"] if r["accession"] not in ("", ".") else r["seqid"]

    if r["locus_id"] in ("", "."):
        raise ValueError("Missing locus ID for " + r["source_id"])

    loci[r["species"], chrom].add(r["locus_id"])


# 2. recover conserved flanking markers
markers = ("STC1", "DOCK5")

cobra = {}

for r in read("step5_1_anchor_globOG.tsv"):

    if r["species"] == "N_naja" and r["marker"] in markers:

        if r["ref_n"] == r["target_n"] == "1" and r["candidate_id"] not in ("", "."):

            cobra[r["seqid"], r["candidate_id"]] = r["marker"]


hits = defaultdict(list)

for r in read("step5_1_flanks.tsv"):

    sp, chrom = r["species"], r["seqid"]

    if sp == "N_naja":

        name = cobra.get((chrom, r["gene_id"]))

    else:

        name = r["name"] if r["name"] not in ("", ".") else r["product"]

    if name in markers:

        hits[sp, chrom, name].append(r)


# 3. determine genomic boundaries and display orientation
rows = []

for (sp, chrom), ids in loci.items():

    pair = []

    for name in markers:

        matches = hits[sp, chrom, name]

        if len(matches) != 1:
            raise ValueError(f"{sp} {chrom}: found {len(matches)} matches for {name}")

        pair.append((name, matches[0]))


    (lm, left), (rm, right) = sorted(pair, key=lambda x: int(x[1]["start"]))

    gap = int(right["start"]) - int(left["end"]) - 1

    if left["side"] != "left" or right["side"] != "right" or gap < 0:
        raise ValueError(f"{sp}: markers do not bracket the region")

    start, end = int(left["start"]), int(right["end"])

    display = "forward" if lm == "STC1" else "reverse"

    rows.append([
        sp, chrom, len(ids), lm, rm, display,
        end - start + 1, gap, start, end,
        left["gene_id"], right["gene_id"]
    ])


# 4. export comparative interval information
if not rows:
    raise ValueError("No included SVMP records")

header = "species seqid loci left_marker right_marker display panel_bp between_anchors_bp panel_start panel_end left_id right_id".split()

out.parent.mkdir(parents=True, exist_ok=True)

with out.open("w", newline="") as f:

    w = csv.writer(f, delimiter="\t", lineterminator="\n")

    w.writerow(header)

    w.writerows(rows)


# 5. summarize results
print(*header[:8], sep="\t")

for row in rows:

    print(*row[:8], sep="\t")

print("Panels:", len(rows), "Included loci:", sum(row[2] for row in rows))

print(out)

PY
```
The output should look like this when summarized:
| Species | Chromosome | SVMP loci | Left anchor | Right anchor | Display orientation | Panel length (bp) | Inter-anchor distance (bp) |
|---|---|---:|---|---|---|---:|---:|
| *G. ussuriensis* | G_ussuri_chr9 | 17 | STC1 | DOCK5 | Forward | 1,126,874 | 1,010,932 |
| *C. adamanteus* | Cadam_mi-1 | 23 | DOCK5 | STC1 | Reverse | 1,236,168 | 1,127,696 |
| *C. gasperettii* | CM101933.1 | 13 | DOCK5 | STC1 | Reverse | 1,165,049 | 1,055,515 |
| *N. naja* | CM019156.1 | 7 | STC1 | DOCK5 | Forward | 1,116,537 | 999,675 |

#### Step 3: Prepare plotting data and generate microsynteny figures