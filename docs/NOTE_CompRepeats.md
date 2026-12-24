## Comparative repeat landscapes among different viperid species
We previously [soft-masked](https://github.com/yucheols/Gloydius_ussuriensis_genome_assembly/blob/main/docs/08_Annotation.md#post-hi-c-repeat-masking-soft-masking-using-earl-grey) our scaffolded genome assembly using `Earl Grey`. While genome annotation was a primary reason for soft-masking, this provides an opportunity to investigate the repeat landscapes across several related species. 

We included several viperid species in this project as comparative taxa. For example, see the [chromosomal macrosynteny](https://github.com/yucheols/Gloydius_ussuriensis_genome_assembly/blob/main/docs/12_ChromosomeSynteny.md#12-chromosomal-macrosynteny) analysis. We can easily run `Earl Grey` on these genomes to get their respective repeat landscapes.

For example, below is the script for *Crotalus adamanteus*. To apply this to other species, you only need to set the `SPECIES` variable to the correct one. I ended up using *G. shedaoensis*, *C. adamanteus*, *B. insularis*, and *C. gasperettii*.
```sh
#!/bin/bash
#SBATCH --job-name=earlGrey_Cada
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=300G
#SBATCH --time=180:00:00
#SBATCH --partition=compute
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err

# Repeat annotation and soft masking for Crotalus adamanteus
source ~/.bash_profile || exit 1
conda activate earlgrey || exit 1
set -euo pipefail

PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
SPECIES="Crotalus_adamanteus"
GENOME="${PROJECT}/synteny/assemblies_synteny/${SPECIES}/${SPECIES}.genome.fa"

outpath="${PROJECT}/annotation/soft_masked"
outdir="${outpath}/${SPECIES}_EarlGrey"
summary="${outdir}/${SPECIES}_summaryFiles"
landscape="${outdir}/${SPECIES}_RepeatLandscape"

# Check the input before running Earl Grey
if [[ ! -f "$GENOME" || ! -r "$GENOME" || ! -s "$GENOME" ]]; then
    echo "ERROR: Missing, unreadable or empty FASTA: $GENOME" >&2
    exit 1
fi

mkdir -p "$outpath"

echo "Starting Earl Grey for $SPECIES: $(date)"
earlGrey -g "$GENOME" -s "$SPECIES" -o "$outpath" -d yes -t "$SLURM_CPUS_PER_TASK"

# Verify the soft-masked genome and both repeat landscape inputs
masked="${summary}/${SPECIES}.softmasked.fasta"
counts="${summary}/${SPECIES}.highLevelCount.txt"
divergence="${landscape}/${SPECIES}.filteredRepeats.withDivergence.gff"

for file in "$masked" "$counts" "$divergence"; do
    if [[ ! -s "$file" ]]; then
        echo "ERROR: Missing or empty Earl Grey output: $file" >&2
        exit 1
    fi
    echo "Found: $file"
done

if ! LC_ALL=C grep -qi 'KIMURA80=[0-9]' "$divergence"; then
    echo "ERROR: No numeric Kimura distances found in $divergence" >&2
    exit 1
fi

echo "Finished Earl Grey for $SPECIES: $(date)"
``` 