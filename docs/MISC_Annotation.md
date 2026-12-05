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

...Also let's get proteins from other snake species. Dylan already created the longest isoform fasta file from these species. Let's just copy them over:
```sh
cp /home/ddebaun/mendel-nas1/funann_leio/snake_proteomes/snakes_6sp.longest_isoform.faa /home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/annotation/proteomes
``` 