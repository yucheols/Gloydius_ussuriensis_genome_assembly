## PSMC parameter sensitivity test
Our PSMC run produced a sharp peak indicative of population increase towards the present, and some bootstrap replicates show sharp decreases in Ne immediately following this peak. A paper by [Hilgers et al. (2025)](https://www.cell.com/current-biology/fulltext/S0960-9822(24)01239-9) demostrated that apparently false PSMC curves (sharp peak in Ne in the second time interval immediately followed by population crash in the first [i.e., most recent] time interval of estimation) can occur when default parameters are used. We also used this paramter and we should realize that this was optimized for humans. 

The time window specification for this default parameter is: 4x1 + 25x2 + 4x1 + 6x1. What this means is, the first four time intervals are grouped into one big interval (hence 4x1), the next 25 intervals are grouped into sets of 2 intervals (hence 25x2), etc. The problem here (as I understand it) is that when Ne is estimated for this large first interval, and when population decline occurs in this interval, PSMC will overcompensate for this by inferring exaggerated Ne peak in the immediately preceding time interval. Obviously, bootstrapping is insufficient to overcome this potential technical artifact because it only serves to test the runs *within* a set parameterization. The only way to directly test for this is modifying this time interval specification.

Here, we will test whether the use of this parameter produced the apparent peak we saw in our primary run. Following the style of Hilgers et al., we will test two different modifications of this time interval parameter:
  1) Dividing the first time interval into 2: `-p 2 + 2 + 25 × 2 + 4 + 6`
  2) Dividing the first time interval into 4: `-p 1 + 1 + 1 + 1 + 25 × 2 + 4 + 6`

We will run this with 500 iterations and examine the primary fit to see if the Ne peak we initially estimated was indeed an artifact.

Therefore, our parameter testing scheme is:
| Parameter | M1 — Baseline | M2 — Intermediate | M3 — High resolution |
|---|---|---|---|
| `-p` | `4+25*2+4+6` | `2+2+25*2+4+6` | `1+1+1+1+25*2+4+6` |
| Atomic time intervals | 64 | 64 | 64 |
| Free Nₑ parameters | 28 | 29 | 31 |
| Recent free Nₑ parameters | 1 | 2 | 4 |
| `-N` | 500 | 500 | 500 |
| `-t` | 15 | 15 | 15 |
| `-r` | 5 | 5 | 5 |
| Bootstrap | No | No | No |

Our Illumina-based PSMCAFA file is located here:
```sh
/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/demography_PSMC/03_psmc/AMNH_21010.autosomes.dp4-24.repeatmasked.psmcfa
```

Let's do a quick pre-run check. This will show that the required baseline parameters match our experimental design.
```sh
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
INDIR="${PROJECT}/demography_PSMC/03_psmc"
PREFIX="AMNH_21010.autosomes.dp4-24.repeatmasked"

# check existing files
ls -lh "${INDIR}/${PREFIX}.psmcfa"
ls -lh "${INDIR}/${PREFIX}.psmc"

# check number of input sequences
grep -c '^>' "${INDIR}/${PREFIX}.psmcfa"

# check PSMC parameterization
grep '^MM' "${INDIR}/${PREFIX}.psmc"

# check final iteration
grep '^RD' "${INDIR}/${PREFIX}.psmc" | tail -1

# check final log-likelihood
grep '^LK' "${INDIR}/${PREFIX}.psmc" | tail -5

# check completion
tail -5 "${INDIR}/${PREFIX}.psmc"
```

Now, run parameter testing script. M1 will reuse the existing Illumina-based primary fit after validating its parameterization and completion to avoid an unnecessary 500-iteration run. M2 and M3 will run independently using a SLURM job array.
```sh
#!/bin/bash
#SBATCH --job-name=psmc_param_test_illumina
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=100G
#SBATCH --time=144:00:00
#SBATCH --partition=compute
#SBATCH --array=1-3
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err


# ================================================================
# PSMC parameterization experiment - Illumina-based consensus
#
# Input:
#   Illumina-derived diploid consensus
#   Repeat-masked
#   17 autosomes
#   Depth filter: 4-24x
#
# Models:
#   M1: 4+25*2+4+6
#   M2: 2+2+25*2+4+6
#   M3: 1+1+1+1+25*2+4+6
#
# M1 reuses the existing N500 primary fit.
# M2 and M3 are initialized independently.
#
# Hold all other analytical parameters constant.
# No bootstrap resampling.
# ================================================================

# 1. activate conda environment
source /home/yshin/mendel-nas1/miniconda3/etc/profile.d/conda.sh
conda activate psmc

export LC_ALL=C
set -euo pipefail


# 2. directories and input files
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/demography_PSMC"

INPUT="${PROJECT}/03_psmc"
OUT="${PROJECT}/06_param_test"

PREFIX="AMNH_21010.autosomes.dp4-24.repeatmasked"

PSMCFA="${INPUT}/${PREFIX}.psmcfa"
BASELINE="${INPUT}/${PREFIX}.psmc"

mkdir -p "${OUT}"

# 3. model-specific parameterization
case "${SLURM_ARRAY_TASK_ID}" in
    1)
        MODEL="M1_baseline"
        PATTERN="4+25*2+4+6"
        ;;
    2)
        MODEL="M2_intermediate"
        PATTERN="2+2+25*2+4+6"
        ;;
    3)
        MODEL="M3_high_resolution"
        PATTERN="1+1+1+1+25*2+4+6"
        ;;
    *)
        echo "ERROR: Invalid array task ID"
        exit 1
        ;;
esac


# 4. shared analytical parameters and output files
N_ITER=500
MAX_TIME=15
TR_RATIO=5

RESULT="${OUT}/${MODEL}.psmc"
CHECKSUM="${OUT}/${MODEL}.input.sha256"

TMP=$(mktemp "${OUT}/${MODEL}.psmc.tmp.XXXXXX")

trap 'rm -f "${TMP}"' EXIT


# 5. validate shared input
command -v psmc
test -s "${PSMCFA}"

N_SEQ=$(grep -c '^>' "${PSMCFA}")

if [[ "${N_SEQ}" -ne 17 ]]; then
    echo "ERROR: Expected 17 autosomes but found ${N_SEQ} sequences"
    exit 1
fi

sha256sum "${PSMCFA}" > "${CHECKSUM}"

echo "===== INPUT VALIDATION ====="

ls -lh "${PSMCFA}"

echo "Number of sequences: ${N_SEQ}"

cat "${CHECKSUM}"


# 6. report model configuration
echo
echo "===== PSMC MODEL CONFIGURATION ====="

echo "Individual: AMNH_21010"
echo "Consensus source: Illumina"
echo "Model: ${MODEL}"
echo "Pattern: ${PATTERN}"
echo "EM iterations: ${N_ITER}"
echo "Maximum scaled time: ${MAX_TIME}"
echo "Initial theta/rho ratio: ${TR_RATIO}"
echo "Input: ${PSMCFA}"
echo "Output: ${RESULT}"
echo "Bootstrap: No"

date


# 7. reuse baseline or run alternative models
if [[ "${SLURM_ARRAY_TASK_ID}" -eq 1 ]]; then

    echo
    echo "===== REUSING EXISTING BASELINE ====="

    test -s "${BASELINE}"

    echo "Original baseline: ${BASELINE}"

    cp "${BASELINE}" "${TMP}"

else

    echo
    echo "===== RUNNING ${MODEL} ====="

    psmc \
        -N "${N_ITER}" \
        -t "${MAX_TIME}" \
        -r "${TR_RATIO}" \
        -p "${PATTERN}" \
        -o "${TMP}" \
        "${PSMCFA}"

fi


# 8. validate parameterization and completion
test -s "${TMP}"

if ! grep -Fq "pattern:${PATTERN}," "${TMP}"; then
    echo "ERROR: Incorrect time interval pattern"
    exit 1
fi

if ! grep -Fq "n_iterations:${N_ITER}, skip:1, max_t:${MAX_TIME}, theta/rho:${TR_RATIO}" "${TMP}"; then
    echo "ERROR: Incorrect shared analytical parameters"
    exit 1
fi

LAST_RD=$(awk '$1=="RD" {rd=$2} END {print rd}' "${TMP}")

if [[ "${LAST_RD}" != "${N_ITER}" ]]; then
    echo "ERROR: Expected iteration ${N_ITER}"
    echo "Observed final iteration: ${LAST_RD}"
    exit 1
fi

if [[ "$(tail -n 1 "${TMP}")" != "//" ]]; then
    echo "ERROR: Incomplete PSMC output"
    exit 1
fi

# verify input integrity
sha256sum -c "${CHECKSUM}"

# save validated result
mv "${TMP}" "${RESULT}"


# 9. report final model statistics
echo
echo "===== FINAL MODEL STATISTICS ====="

awk '
    $1=="RD" {rd=$2}
    $1=="LK" {previous_lk=lk; lk=$2}
    $1=="TR" {theta=$2; rho=$3}
    $1=="QD" {qd_before=$2; qd_after=$3}

    END {
        print "Final iteration:", rd
        print "Final log-likelihood:", lk
        print "Previous log-likelihood:", previous_lk
        print "Final delta LK:", lk-previous_lk
        print "Final theta:", theta
        print "Final rho:", rho
        print "Final Q-before-opt:", qd_before
        print "Final Q-after-opt:", qd_after
    }
' "${RESULT}"

echo

ls -lh "${RESULT}"

echo
echo "===== ${MODEL} COMPLETE ====="

date
```