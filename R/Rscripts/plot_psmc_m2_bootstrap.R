# ============================================================
# plot M2 PSMC demographic history with bootstrap replicates
#
# PSMC parameterization:
#   -p "2+2+25*2+4+6" -N 500 -t 15 -r 5
#   64 atomic time intervals; 29 free Ne parameters
#   100 bootstrap replicates
#
# scaling:
#   mutation rate   = 1.25e-8 / site / generation
#   generation time = 3 years
#   bin size        = 100 bp
#
# Extract RD500 directly from raw PSMC outputs
# Scale each trajectory using its own theta0
# Retain all atomic time intervals and Ne estimates
# Generate linear and logarithmic Ne plots
# Use pseudo-logarithmic time axis
# ============================================================


# clear workspace 
rm(list = ls(all.names = T))
gc()


# load packages
library(ggplot2)
library(dplyr)
library(scales)


#####  part 1 ::: paths and settings ----------
root <- '//wsl.localhost/Ubuntu/home/yshin/Gloydius_ussuriensis_genome_assembly'
if (!dir.exists(root)) root <- '/home/yshin/Gloydius_ussuriensis_genome_assembly'

datadir <- file.path(root, 'R', 'Rdata', 'psmc_m2_bootstrap')
plotdir <- file.path(root, 'R', 'Rplots')

main_file <- file.path(datadir, 'M2_intermediate.psmc')
bootstrap_files <- file.path(datadir, sprintf('bootstrap_%03d.psmc', 1:100))
qc_file <- file.path(datadir, 'bootstrap_m2_QC_summary.tsv')

dir.create(plotdir, recursive = T, showWarnings = F)

# demographic scaling and PSMC settings
mu <- 1.25e-8
generation_time <- 3
bin_size <- 100
final_iteration <- 500
expected_pattern <- '2+2+25*2+4+6'
include_terminal_group <- T

# verify input files
stopifnot(all(file.exists(c(main_file, bootstrap_files))))


#####  part 2 ::: read and scale raw PSMC outputs ----------
read_psmc <- function(file, replicate, type) {
  
  x <- readLines(file, warn = F)
  
  # verify time partition and retrieve skip parameter
  pattern <- sub('.*pattern:([^,[:space:]]+).*', '\\1', grep('^MM.*pattern:', x, value = T)[1])
  skip <- as.numeric(sub('.*skip:([0-9]+).*', '\\1', grep('^MM.*skip:', x, value = T)[1]))
  stopifnot(pattern == expected_pattern, is.finite(skip), skip > 0)
  
  # extract final EM iteration
  rd <- grep('^RD[[:space:]]+', x)
  stopifnot(length(rd) > 0)
  stopifnot(as.integer(sub('^RD[[:space:]]+', '', trimws(x[tail(rd, 1)]))) == final_iteration)
  block <- x[tail(rd, 1):length(x)]
  stopifnot(any(grepl('^//', block)))
  
  # extract theta0, rho0 and optional time offset
  tr <- scan(text = sub('^TR[[:space:]]+', '', grep('^TR[[:space:]]+', block, value = T)), quiet = T)
  dt <- grep('^DT[[:space:]]+', block, value = T)
  dt <- if (length(dt) == 0) 0 else as.numeric(strsplit(trimws(dt[1]), '[[:space:]]+')[[1]][2])
  stopifnot(length(tr) >= 2, all(is.finite(tr[1:2])), all(tr[1:2] > 0), is.finite(dt))
  
  # extract atomic time intervals and relative Ne estimates
  rs <- read.table(text = paste(grep('^RS[[:space:]]+', block, value = T), collapse = '\n'), header = F)
  stopifnot(nrow(rs) == 64, ncol(rs) >= 4, all(rs[[2]] == 0:63), all(diff(rs[[3]]) > 0))
  
  # scale demographic estimates following psmc_plot.pl
  # N0 = theta0 / (4 * mutation rate * effective bin size)
  # time = 2 * N0 * scaled time * generation time
  # Ne is expressed in units of 10^4
  N0 <- tr[1] / (4 * mu * bin_size * skip)
  
  data.frame(years = 2 * N0 * (rs[[3]] + dt) * generation_time, Ne = N0 * rs[[4]] / 1e4, replicate = replicate, type = type, interval = rs[[2]], theta0 = tr[1], rho0 = tr[2], N0 = N0, iteration = final_iteration)
}


#####  part 3 ::: primary and bootstrap estimates ----------
primary <- read_psmc(main_file, replicate = 0, type = 'Primary') %>% arrange(years)
bootstrap <- bind_rows(lapply(1:100, function(i) read_psmc(bootstrap_files[i], replicate = i, type = 'Bootstrap'))) %>% arrange(replicate, years)
all_data <- bind_rows(primary, bootstrap)

# validate scaled demographic estimates
stopifnot(nrow(all_data) == 101 * 64, n_distinct(bootstrap$replicate) == 100)
stopifnot(all(is.finite(all_data$years)), all(is.finite(all_data$Ne)))
stopifnot(all(all_data$years >= 0), all(all_data$Ne > 0))


#####  part 4 ::: verify bootstrap QC ----------
scaling_table <- all_data %>% distinct(type, replicate, theta0, rho0, N0, iteration)

if (file.exists(qc_file)) {
  qc <- read.delim(qc_file)
  stopifnot(nrow(qc) == 100, setequal(qc$replicate, 1:100), all(qc$final_iteration == 500))
  stopifnot(all(qc$supported_parameters20 == 29), all(qc$supported_parameters500 == 29), all(qc$min_support500 >= 10))
  
  # verify scaling parameters against existing QC results
  qc_check <- scaling_table %>% filter(type == 'Bootstrap') %>% left_join(qc %>% select(replicate, theta0_qc = theta0, rho0_qc = rho0), by = 'replicate')
  stopifnot(all(abs(qc_check$theta0 - qc_check$theta0_qc) < 1e-6), all(abs(qc_check$rho0 - qc_check$rho0_qc) < 1e-6))
} else {
  warning('Bootstrap QC summary not found')
}


#####  part 5 ::: summarize demographic estimates ----------
summary_table <- all_data %>%
  group_by(type) %>%
  dplyr::summarise(n_replicates = n_distinct(replicate), min_year = min(years), max_year = max(years), min_Ne = min(Ne) * 1e4, max_Ne = max(Ne) * 1e4, .groups = 'drop')

bootstrap_peaks <- bootstrap %>%
  group_by(replicate) %>%
  dplyr::summarise(peak_Ne = max(Ne) * 1e4, peak_year = years[which.max(Ne)], peak_interval = interval[which.max(Ne)], .groups = 'drop')

# PSMC demographic summary
print(as.data.frame(summary_table), row.names = F, digits = 8)

# Largest primary Ne estimates
print(primary %>% arrange(desc(Ne)) %>% mutate(Ne = Ne * 1e4) %>% select(interval, years, Ne) %>% head(10))

# Bootstrap peak Ne distribution
print(summary(bootstrap_peaks$peak_Ne))

# Bootstrap peak timing distribution
print(summary(bootstrap_peaks$peak_year))


#####  part 6 ::: prepare plotting data ----------

# optionally exclude terminal group from visualization only
plot_data <- if (include_terminal_group) all_data else filter(all_data, interval < 58)

primary_plot <- plot_data %>% filter(type == 'Primary')
bootstrap_plot <- plot_data %>% filter(type == 'Bootstrap')


#####  part 7 ::: axis settings ----------

# pseudo-logarithmic time axis accommodates time zero
max_year <- max(plot_data$years)
min_display_year <- 10^3.5

x_trans <- pseudo_log_trans(sigma = 100, base = 10)
x_breaks <- 10^(4:max(4, ceiling(log10(max_year))))
x_labels <- function(x) label_parse()(ifelse(x == 0, '0', paste0('10^', log10(x))))

# logarithmic Ne axis limits
log_ymin <- 10^floor(log10(min(plot_data$Ne)))
log_ymax <- 10^ceiling(log10(max(plot_data$Ne)))
log_ybreaks <- 10^seq(log10(log_ymin), log10(log_ymax), by = 1)

# linear Ne display limits
linear_ymax <- 50
linear_ybreaks <- seq(0, linear_ymax, by = 10)

# LGM interval (years before present) color shading
lgm_start <- 19000
lgm_end <- 26500


#####  part 8 ::: colors and plotting theme ----------
bootstrap_color <- '#91CBC8'
primary_color <- '#4FA7A0'

psmc_theme <- theme_classic(base_size = 14) +
  theme(axis.title = element_text(size = 15), axis.title.x = element_text(margin = margin(t = 10)), axis.title.y = element_text(margin = margin(r = 15)), axis.text = element_text(size = 13, color = 'black'), axis.line = element_blank(), axis.ticks = element_line(linewidth = 0.7), panel.border = element_rect(fill = NA, color = 'black', linewidth = 1.0), plot.margin = margin(10, 15, 10, 10))


#####  part 9 ::: base PSMC plot ----------
p <- ggplot() +
  annotate('rect', xmin = lgm_start, xmax = lgm_end, ymin = 0, ymax = Inf, fill = 'grey70', alpha = 0.25) +
  geom_step(data = bootstrap_plot, aes(x = years, y = Ne, group = replicate), color = bootstrap_color, linewidth = 0.6, alpha = 0.15, direction = 'hv') +
  geom_step(data = primary_plot, aes(x = years, y = Ne), color = primary_color, linewidth = 1.6, direction = 'hv') +
  scale_x_continuous(trans = x_trans, breaks = x_breaks, labels = x_labels, expand = expansion(mult = c(0, 0.02))) +
  labs(x = 'Time since present (years BP)', y = expression('Effective population size (' * "\u00D7" * 10^4 * ')')) +
  psmc_theme


#####  part 10 ::: linear Ne plot ----------
p_linear <- p +
  scale_y_continuous(breaks = seq(0, 25, by = 5), labels = label_number(accuracy = 1), expand = expansion(mult = c(0, 0))) +
  coord_cartesian(xlim = c(min_display_year, max_year), ylim = c(0, 25), expand = F)

print(p_linear)


#####  part 11 ::: logarithmic Ne plot ----------
p_log <- p +
  scale_y_log10(breaks = log_ybreaks[log_ybreaks >= 1], labels = label_number(accuracy = 1, big.mark = ','), expand = expansion(mult = c(0.02, 0.02))) +
  coord_cartesian(xlim = c(min_display_year, max_year), ylim = c(log_ymin, log_ymax), expand = F)

print(p_log)


#####  part 12 ::: save figures ----------
ggsave(filename = file.path(plotdir, 'AMNH_21010_PSMC_M2_bootstrap_full_linear.png'), plot = p_linear, width = 8, height = 6, dpi = 800)
ggsave(filename = file.path(plotdir, 'AMNH_21010_PSMC_M2_bootstrap_full_log.png'), plot = p_log, width = 8, height = 6, dpi = 800)


#####  part 13 ::: save scaled data and summary statistics ----------
write.csv(all_data, file.path(datadir, 'PSMC_M2_bootstrap_scaled_trajectories.csv'), row.names = F)
write.csv(summary_table, file.path(datadir, 'PSMC_M2_bootstrap_full_summary.csv'), row.names = F)
write.csv(bootstrap_peaks, file.path(datadir, 'PSMC_M2_bootstrap_peak_estimates.csv'), row.names = F)
write.csv(scaling_table, file.path(datadir, 'PSMC_M2_bootstrap_scaling_parameters.csv'), row.names = F)

cat('Primary trajectories: 1\n')
cat('Bootstrap trajectories:', n_distinct(bootstrap$replicate), '\n')
cat('Total scaled observations:', nrow(all_data), '\n')
cat('Observations exceeding linear Ne display limit:', sum(plot_data$Ne > linear_ymax), '\n')
cat('Figures saved to:', plotdir, '\n')
