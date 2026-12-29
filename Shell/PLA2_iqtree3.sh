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