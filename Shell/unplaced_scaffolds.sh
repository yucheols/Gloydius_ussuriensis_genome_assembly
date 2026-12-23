#!/bin/bash
#SBATCH --job-name=unplaced_scaffolds
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --partition=compute
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err

# activate EarlGrey conda environment and run the repeat annotation on unplaced scaffolds, then summarize the results and compare to chromosomes
source ~/.bash_profile || exit 1
conda activate earlgrey || exit 1
set -euo pipefail

python -u - <<'PY'
import csv, os, shutil, subprocess
from pathlib import Path

root = Path("/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo")
fa = root / "final_assembly" / "curated"
sp = "Gloydius_ussuriensis"
prefix = sp + "_AMNH_21010"
eg = root / "annotation" / "soft_masked" / (sp + "_EarlGrey")
summary = eg / (sp + "_summaryFiles")
out = fa.parent / "unplaced_qc" / os.environ["SLURM_JOB_ID"]
out.mkdir(parents=True, exist_ok=False)
print("Output directory", out)

# 1. Read both FASTAs directly. Include gap bases in assembly span.
def sizes(path):
    d = {}
    with path.open("rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                name = line[1:].split()[0].decode()
                if name in d:
                    raise ValueError(f"Duplicate ID {name} in {path}")
                d[name] = 0
            elif line.strip():
                d[name] += len(line.strip())
    if not d or min(d.values()) == 0:
        raise ValueError(f"Missing or empty sequences in {path}")
    return d

c = sizes(fa / (prefix + "_curated_scaffold11_split.fa"))
u = sizes(fa / (prefix + "_unplaced_lowconf_scaffolds.fa"))

if len(c) != 19 or c.keys() & u.keys() or any(f"scaffold_{i}" in u for i in range(1, 19)):
    raise ValueError("Check chromosome and unplaced FASTA membership")

cb, ub = sum(c.values()), sum(u.values())
total = cb + ub

def report(file, rows):
    text = "".join("\t".join(map(str, row)) + "\n" for row in rows)
    (out / file).write_text(text)
    print(text, end="")

report("assembly_span.tsv", [
    ("group", "sequences", "bp", "pct_assembly"),
    ("chromosomes", len(c), cb, f"{100*cb/total:.6f}"),
    ("unplaced", len(u), ub, f"{100*ub/total:.6f}"),
    ("combined", len(c)+len(u), total, "100.000000")
])

# Check against the original YaHS assembly
prior = fa.parent / (prefix + "_chromosome_level.fa.fai")

if prior.is_file():
    original = {r.split()[0]: int(r.split()[1]) for r in prior.read_text().splitlines()}
    for i in range(1, 19):
        original.pop(f"scaffold_{i}")
    if original != u:
        print("Differences from original YaHS (ID, original bp, current bp)")
        for k in sorted(original.keys() | u.keys()):
            if original.get(k) != u.get(k):
                print(k, original.get(k), u.get(k))

# 2. Use the chromosome repeat library and the same definitions for both groups.
def coverage(path, bp):
    with path.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    if {int(r["Genome Size"]) for r in rows} != {bp}:
        raise ValueError(f"FASTA and Earl Grey lengths disagree for {path}")

    d = {r["TE Classification"]: int(r["Coverage (bp)"]) for r in rows}

    inter = d["Total Interspersed Repeat"]
    other = d["Other (Simple Repeat, Microsatellite, RNA)"]

    # Avoid double-counting nested repeats
    if not 0 <= inter <= inter + other <= bp:
        raise ValueError(f"Invalid repeat coverage in {path}")

    return (bp, inter, f"{100*inter/bp:.6f}", other, inter+other, f"{100*(inter+other)/bp:.6f}")

# Read existing chromosome results
chr_result = coverage(summary / (sp + ".highLevelCount.txt"), cb)

# Locate the existing species-specific repeat library
lib = sp + "-families.fa.strained"
library = summary / lib

if not library.is_file():
    library = eg / (sp + "_strainer") / lib

# Work on copies to preserve the original files
shutil.copyfile(library, out / "library.fa")
shutil.copyfile(fa / (prefix + "_unplaced_lowconf_scaffolds.fa"), out / "unplaced.fa")

# Annotate repeats on unplaced scaffolds
subprocess.run([
    "earlGreyAnnotationOnly",
    "-g", str(out / "unplaced.fa"),
    "-s", "GussUnplaced",
    "-o", str(out),
    "-l", str(out / "library.fa"),
    "-t", os.environ["SLURM_CPUS_PER_TASK"]
], cwd=out, check=True)

# Summarize repeat content
counts = out / "GussUnplaced_EarlGrey/GussUnplaced_summaryFiles/GussUnplaced.highLevelCount.txt"

un_result = coverage(counts, ub)

report("repeat_comparison.tsv", [
    ("group", "bp", "interspersed_bp", "interspersed_pct", "other_bp", "repeat_bp", "repeat_pct"),
    ("chromosomes", *chr_result),
    ("unplaced", *un_result)
])

print(f"Unplaced minus chromosomes = {100*(un_result[4]/ub-chr_result[4]/cb):+.4f} percentage points")
PY