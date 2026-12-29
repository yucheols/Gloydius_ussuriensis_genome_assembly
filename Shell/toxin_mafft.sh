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