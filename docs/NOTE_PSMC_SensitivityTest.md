## PSMC parameter sensitivity test
Our PSMC run produced a sharp peak indicative of population increase towards the present, and some bootstrap replicates show sharp decreases in Ne immediately following this peak. A paper by [Hilgers et al. (2025)](https://www.cell.com/current-biology/fulltext/S0960-9822(24)01239-9) demostrated that apparently false PSMC curves (sharp peak in Ne in the second time interval immediately followed by population crash in the first [i.e., most recent] time interval of estimation) can occur when default parameters are used. We also used this paramter and we should realize that this was optimized for human genomes originally used by [Li and Durbin (2011)](https://www.nature.com/articles/nature10231) in their paper introducing PSMC. 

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

Once this finishes running, generate the plotting data using `psmc_plot.pl`:
```sh
# 1. activate conda environment
conda activate psmc

# 2. directories
WORK="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/demography_PSMC/06_param_test"
OUT="${WORK}/plot_data"

mkdir -p "${OUT}"

# 3. check input files
ls -lh "${WORK}"/M*.psmc

# 4. generate plotting data
# mutation rate = 1.25e-8/site/generation
# generation time = 3 years
# bin size = 100 bp
# iteration = 500

for MODEL in M1_baseline M2_intermediate M3_high_resolution; do

    echo "Processing ${MODEL}"

    psmc_plot.pl \
        -R \
        -n 500 \
        -u 1.25e-8 \
        -g 3 \
        -s 100 \
        "${OUT}/${MODEL}" \
        "${WORK}/${MODEL}.psmc"

done

# 5. check output files
ls -lh "${OUT}"/*.0.txt

# inspect the first few rows
head -5 "${OUT}"/*.0.txt
```

Now, let's scp the required files to a local directory:
```sh
# 1. directories
SOURCE="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/demography_PSMC/06_param_test"
DEST="/home/yshin/Gloydius_ussuriensis_genome_assembly/inputs/psmc_param_test"

mkdir -p "${DEST}"

# 2. transfer scaled plotting files
scp "yshin@mendel.sdmz.amnh.org:${SOURCE}/plot_data/M*.0.txt" "${DEST}/"

# 3. transfer original PSMC outputs
scp "yshin@mendel.sdmz.amnh.org:${SOURCE}/M*.psmc" "${DEST}/"

# 4. verify transferred files
ls -lh "${DEST}"
```

Plot the sensitivity test results using this R script:
```sh
# ============================================================
# PSMC parameter sensitivity test
#
# M1: 4+25*2+4+6
# M2: 2+2+25*2+4+6
# M3: 1+1+1+1+25*2+4+6
#
# Mutation rate: 1.25e-8/site/generation
# Generation time: 3 years
# EM iterations: 500
#
# Scaling already applied using psmc_plot.pl
# Column 1 = years before present
# Column 2 = Ne / 10^4
# ============================================================


#####  part 1 ::: clear workspace ----------
rm(list = ls(all.names = T))
gc()


#####  part 2 ::: load packages ----------
library(ggplot2)
library(dplyr)
library(scales)


#####  part 3 ::: paths ----------
root <- '//wsl.localhost/Ubuntu/home/yshin/Gloydius_ussuriensis_genome_assembly'
if (!dir.exists(root)) root <- '/home/yshin/Gloydius_ussuriensis_genome_assembly'

datadir <- file.path(root, 'inputs', 'psmc_param_test')
plotdir <- file.path(root, 'R', 'Rplots')

dir.create(plotdir, recursive = T, showWarnings = F)


#####  part 4 ::: plotting parameters ----------
# temporal ranges
full_range <- c(1e3, 2e6)

# linear Ne axis (units of 10^4)
linear_ylim <- c(0, 40)
linear_breaks <- seq(0, 40, by = 10)

# model names and labels
model_names <- c('M1_baseline', 'M2_intermediate', 'M3_high_resolution')
model_labels <- c('M1: Baseline', 'M2: Intermediate', 'M3: High resolution')

# model colors
model_colors <- c('M1: Baseline' = '#4FA7A0', 'M2: Intermediate' = '#C96C66', 'M3: High resolution' = '#648FCA')
model_linetypes <- c('M1: Baseline' = 'solid', 'M2: Intermediate' = 'solid', 'M3: High resolution' = 'dashed')


#####  part 5 ::: import PSMC trajectories ----------
read_psmc <- function(model, label) {
  infile <- file.path(datadir, paste0(model, '.0.txt'))
  if (!file.exists(infile)) stop(paste('Missing input:', infile))
  
  x <- read.table(infile, header = F)
  
  if (ncol(x) < 2 || nrow(x) == 0) stop(paste('Invalid input:', infile))
  data.frame(years = x[[1]], Ne = x[[2]], model = label)
}

data <- bind_rows(Map(read_psmc, model_names, model_labels))
data$model <- factor(data$model, levels = model_labels)
data <- data %>% arrange(model, years)

# validate imported trajectories
stopifnot(all(is.finite(data$years)), all(is.finite(data$Ne)))
stopifnot(all(data$years >= 0), all(data$Ne > 0))

print(table(data$model))


#####  part 6 ::: summarize trajectories ----------
summary_table <- data %>%
  group_by(model) %>%
  summarise(n_intervals = n(), min_year = min(years), max_year = max(years), 
            min_Ne = min(Ne) * 1e4, max_Ne = max(Ne) * 1e4, peak_year = years[which.max(Ne)], .groups = 'drop')

print(as.data.frame(summary_table), row.names = F, digits = 6)


#####  part 7 ::: prepare plotting data ----------
# replace zero for logarithmic plotting only
plotdata <- data %>% mutate(plot_years = ifelse(years == 0, 1, years))

# logarithmic Ne limits
# round outward to powers of ten to retain extreme estimates
log_ylim <- c(10^floor(log10(min(plotdata$Ne))), 10^ceiling(log10(max(plotdata$Ne))))
log_breaks <- 10^seq(log10(log_ylim[1]), log10(log_ylim[2]), by = 1)

print(log_ylim)


#####  part 8 ::: common theme ----------
psmc_theme <- theme_classic(base_size = 14) +
  theme(axis.title = element_text(size = 15),
        axis.title.x = element_text(margin = margin(t = 10)),
        axis.title.y = element_text(margin = margin(r = 12)),
        axis.text = element_text(size = 12, color = 'black'),
        axis.line = element_blank(),
        axis.ticks = element_line(linewidth = 0.7),
        panel.border = element_rect(fill = NA, color = 'black', linewidth = 1),
        plot.caption = element_text(size = 10, hjust = 0),
        legend.position = 'bottom',
        legend.title = element_blank(),
        legend.text = element_text(size = 12),
        legend.key.width = grid::unit(1.2, 'cm'),
        plot.margin = margin(10, 15, 10, 15))


#####  part 9 ::: plotting function ----------
plot_psmc <- function(xrange, log_y = F) {
  p <- ggplot(plotdata, aes(x = plot_years, y = Ne, color = model, linetype = model, group = model)) +
    geom_step(linewidth = 1.2, direction = 'hv') +
    scale_color_manual(values = model_colors) +
    scale_linetype_manual(values = model_linetypes) +
    scale_x_log10(breaks = 10^(3:6), labels = label_log(base = 10)) +
    labs(x = 'Time since present (years BP)', y = expression('Effective population size (' * "\u00D7" * 10^4 * ')')) +
    psmc_theme
  
  if (log_y) {
    
    # retain the full magnitude of all inferred Ne values
    p <- p + scale_y_log10(breaks = log_breaks, labels = label_log(base = 10)) + coord_cartesian(xlim = xrange, ylim = log_ylim, expand = F)
  } else {
    
    # zoom in without removing the underlying data
    p <- p +
      scale_y_continuous(breaks = linear_breaks, labels = label_number()) +
      coord_cartesian(xlim = xrange, ylim = linear_ylim, expand = F)
  }
  return(p)
}


#####  part 10 ::: linear Ne axis ----------
p_linear <- plot_psmc(full_range, log_y = F)
print(p_linear)


#####  part 11 ::: logarithmic Ne axis ----------
p_log <- plot_psmc(full_range, log_y = T)
print(p_log)


#####  part 12 ::: save figures ----------
ggsave(filename = file.path(plotdir, 'PSMC_param_test_illumina_linear.png'), plot = p_linear, width = 8, height = 5.5, dpi = 800)
ggsave(filename = file.path(plotdir, 'PSMC_param_test_illumina_log.png'), plot = p_log, width = 8, height = 5.5, dpi = 800)


#####  part 13 ::: save summary table ----------
write.csv(summary_table, file.path(datadir, 'PSMC_param_test_illumina_summary.csv'), row.names = F)
```

This is what the output looks like:
![alt text](/docs/etc/PSMC_param_test_illumina_linear.png)

The patterns are quite consistent with the results of Hilgers et al. in that only the M1 (which used the default human-optimized parameters) inferred extreme population size peak in recent time. On the other hand, the other two models (M2 and M3), which subdivided the first time interval into smaller chunks, do not show this pattern.

I decided to keep M2 as our primary PSMC result. This is because M1 clearly suffers from parameter artifacts, and M3 has two additional population size paramters than M2 (`-p 2 + 2 + 25 x 2 + 4 + 6` vs. `-p 1 + 1 + 1 + 1 + 25 x 2 + 4 + 6`) while showing same broad Ne trajectory as M2.

Now, let's bootrstrap M2:
```sh
#!/bin/bash
#SBATCH --job-name=psmc_bootstrap_m2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=96:00:00
#SBATCH --partition=compute
#SBATCH --array=1-100%20
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%A_%a.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%A_%a.err


# ================================================================
# PSMC bootstrap - alternative parameterization
#
# input:
#   Illumina-derived diploid consensus
#   Repeat-masked
#   17 autosomes
#   Depth filter: 4-24x
#   Existing split PSMCFA from M1 bootstrap
#
# bootstrap replicates:
#   100
#
# parameterization:
#   -N500
#   -t15
#   -r5
#   -p "2+2+25*2+4+6"
#
# alternative parameterization was selected based on:
#   elimination of the extreme population-size peak inferred in the initial model (M1)
#   agreement with M3 in major demographic trends
#   fewer free parameters than M3
#   sufficient recombination support across all 29 parameters
#   relative stability of recent Ne estimates
#
# -b: resample split genomic segments with replacement
#
# each SLURM array task performs one independent bootstrap replicate
# ================================================================

# 1. activate environment
source /home/yshin/mendel-nas1/miniconda3/etc/profile.d/conda.sh
conda activate psmc

export LC_ALL=C
set -euo pipefail

# 2. paths
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/demography_PSMC"
INPUT="${PROJECT}/04_bootstrap/AMNH_21010.autosomes.dp4-24.repeatmasked.split.psmcfa"

BOOTDIR="${PROJECT}/07_bootstrap_m2"
OUTDIR="${BOOTDIR}/replicates"
QCDIR="${BOOTDIR}/qc"

mkdir -p "${OUTDIR}" "${QCDIR}"

# 3. replicate ID and analytical parameters
REP=$(printf "%03d" "${SLURM_ARRAY_TASK_ID}")

N_ITER=500
MAX_TIME=15
TR_RATIO=5
PATTERN="2+2+25*2+4+6"

OUTPUT="${OUTDIR}/bootstrap_${REP}.psmc"
QC="${QCDIR}/bootstrap_${REP}.qc.tsv"

TMP=$(mktemp "${OUTDIR}/bootstrap_${REP}.psmc.tmp.XXXXXX")

trap 'rm -f "${TMP}"' EXIT

# 4. check software and input
command -v psmc

if [[ ! -s "${INPUT}" ]]; then
    echo "ERROR: split PSMCFA missing or empty:"
    echo "${INPUT}"
    exit 1
fi

# 5. report configuration
echo "============================================================"
echo "PSMC alternative parameterization bootstrap replicate ${REP}"
echo "============================================================"
echo "Input:           ${INPUT}"
echo "Output:          ${OUTPUT}"
echo "Iterations:      ${N_ITER}"
echo "Initial max_t:   ${MAX_TIME}"
echo "Theta/rho:       ${TR_RATIO}"
echo "Pattern:         ${PATTERN}"
echo "============================================================"

date

# 6. run bootstrap PSMC
psmc \
    -N "${N_ITER}" \
    -t "${MAX_TIME}" \
    -r "${TR_RATIO}" \
    -b \
    -p "${PATTERN}" \
    -o "${TMP}" \
    "${INPUT}"

# 7. validate output
test -s "${TMP}"

grep -Fq "pattern:${PATTERN}," "${TMP}"
grep -Fq "n_iterations:${N_ITER}, skip:1, max_t:${MAX_TIME}, theta/rho:${TR_RATIO}" "${TMP}"

FINAL_RD=$(awk '$1=="RD" {rd=$2} END {print rd}' "${TMP}")

if [[ "${FINAL_RD}" -ne "${N_ITER}" ]]; then
    echo "ERROR: bootstrap replicate did not reach iteration ${N_ITER}"
    echo "Final RD: ${FINAL_RD}"
    exit 1
fi

if [[ "$(tail -n 1 "${TMP}")" != "//" ]]; then
    echo "ERROR: incomplete bootstrap output"
    exit 1
fi

mv "${TMP}" "${OUTPUT}"

# 8. convergence and interval-specific recombination support
awk -v rep="${REP}" '
    $1=="RD" {rd=$2}
    $1=="LK" {prev_lk=lk; lk=$2}
    $1=="TR" {theta=$2; rho=$3}
    $1=="MT" {mt=$2}
    $1=="MM" && /n_recomb:/ {n_recomb=$NF}

    $1=="RS" && (rd==20 || rd==500) {
        i=$2

        if      (i<2)  g=1
        else if (i<4)  g=2
        else if (i<54) g=3+int((i-4)/2)
        else if (i<58) g=28
        else           g=29

        support[rd,g]+=$5
    }

    END {
        min20=support[20,1]
        min500=support[500,1]

        pass20=0
        pass500=0

        for (g=1; g<=29; g++) {
            if (support[20,g]<min20) min20=support[20,g]
            if (support[500,g]<min500) min500=support[500,g]

            if (support[20,g]>=10) pass20++
            if (support[500,g]>=10) pass500++
        }

        printf "replicate\tfinal_iteration\tfinal_LK\tLK_delta\ttheta0\trho0\tmax_t\tn_recomb\tmin_support20\tmin_support500\tsupported_parameters20\tsupported_parameters500\n"

        printf "%s\t%d\t%.9f\t%.9f\t%s\t%s\t%s\t%s\t%.6f\t%.6f\t%d\t%d\n",
            rep, rd, lk, lk-prev_lk, theta, rho, mt, n_recomb,
            min20, min500, pass20, pass500
    }
' "${OUTPUT}" > "${QC}"

# 9. final report
echo
echo "============================================================"
echo "Alternative parameterization bootstrap ${REP} completed"
echo "============================================================"

cat "${QC}"

echo
ls -lh "${OUTPUT}"

date

echo "============================================================"
```