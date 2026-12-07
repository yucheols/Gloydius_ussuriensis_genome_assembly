# ============================================================
# plot complete PSMC demographic history with bootstrap replicates
#
# PSMC run info:
#   primary N500 estimate
#   100 N500 bootstrap replicates
#
# scaling:
#   mutation rate   = 1.25e-8 / site / generation
#   generation time = 3 years
#
# NOTE:
# psmc_plot.pl output:
#   column 1 = years before present
#   column 2 = Ne / 10^4
#
# No temporal or population-size filtering
# Generate both linear and logarithmic Ne plots
# Pseudo-logarithmic time axis accommodates time zero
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

datadir <- file.path(root, 'R', 'Rdata', 'psmc_bootstrap')
plotdir <- file.path(root, 'R', 'Rplots')
prefix <- file.path(datadir, 'AMNH_21010_PSMC_bootstrap')

dir.create(plotdir, recursive = T, showWarnings = F)


#####  part 4 ::: function to read PSMC outputs ----------
read_psmc <- function(file, replicate, type) {
  if (!file.exists(file)) stop(paste('Missing input:', file))
  x <- read.table(file, header = F, stringsAsFactors = F)
  
  if (ncol(x) < 2 || nrow(x) == 0) stop(paste('Unexpected PSMC plot file:', file))
  data.frame(years = x[[1]], Ne = x[[2]], replicate = replicate, type = type)
}


#####  part 5 ::: primary PSMC estimate ----------
primary <- read_psmc(paste0(prefix, '.0.txt'), replicate = 0, type = 'Primary')
primary <- primary %>% arrange(years)


#####  part 6 ::: bootstrap replicates ----------
bootstrap_list <- lapply(1:100, function(i) {
  read_psmc(paste0(prefix, '.', i, '.txt'), replicate = i, type = 'Bootstrap')
})

bootstrap <- bind_rows(bootstrap_list) %>% arrange(replicate, years)


#####  part 7 ::: validate and summarize data ----------
all_data <- bind_rows(primary, bootstrap)

stopifnot(all(is.finite(all_data$years)))
stopifnot(all(is.finite(all_data$Ne)))
stopifnot(all(all_data$years >= 0))
stopifnot(all(all_data$Ne > 0))
stopifnot(n_distinct(bootstrap$replicate) == 100)

# summarize primary and bootstrap estimates
summary_table <- all_data %>%
  group_by(type) %>%
  summarise(n_replicates = n_distinct(replicate), min_year = min(years), max_year = max(years), 
            min_Ne = min(Ne) * 1e4, max_Ne = max(Ne) * 1e4, .groups = 'drop')

print(as.data.frame(summary_table), row.names = F, digits = 8)

# identify extreme population-size estimates in primary fit
cat('\n===== Largest primary Ne estimates =====\n')
print(primary %>% arrange(desc(Ne)) %>% mutate(Ne = Ne * 1e4) %>% head(10))

# maximum Ne of each bootstrap replicate
bootstrap_peaks <- bootstrap %>% group_by(replicate) %>% summarise(peak_Ne = max(Ne) * 1e4, peak_year = years[which.max(Ne)], .groups = 'drop')

cat('\n===== Bootstrap peak Ne distribution =====\n')
print(summary(bootstrap_peaks$peak_Ne))

cat('\n===== Bootstrap peak timing distribution =====\n')
print(summary(bootstrap_peaks$peak_year))


#####  part 8 ::: axis settings ----------

# no temporal or Ne cutoffs
max_year <- max(all_data$years)

# pseudo-logarithmic transformation:
# approximately logarithmic away from zero
# approximately linear near zero
# permits inclusion of time zero

x_trans <- pseudo_log_trans(sigma = 100, base = 10)
x_breaks <- 10^(4:max(4, ceiling(log10(max_year))))

# format time-axis labels as powers of ten
x_labels <- function(x) {
  label_parse()(ifelse(x == 0, '0', paste0('10^', log10(x))))
}

# logarithmic Ne axis limits
# calculated from all primary and bootstrap estimates
log_ymin <- 10^floor(log10(min(all_data$Ne)))
log_ymax <- 10^ceiling(log10(max(all_data$Ne)))
log_ybreaks <- 10^seq(log10(log_ymin), log10(log_ymax), by = 1)


#####  part 9 ::: colors ----------
bootstrap_color <- '#91CBC8'
primary_color <- '#4FA7A0'


#####  part 10 ::: common plotting theme ----------
psmc_theme <- theme_classic(base_size = 14) +
  theme(axis.title = element_text(size = 15), 
        axis.title.x = element_text(margin = margin(t = 10)), 
        axis.title.y = element_text(margin = margin(r = 15)), 
        axis.text = element_text(size = 13, color = 'black'), 
        axis.line = element_blank(), 
        axis.ticks = element_line(linewidth = 0.7), 
        panel.border = element_rect(fill = NA, color = 'black', linewidth = 1.0), 
        plot.margin = margin(10, 15, 10, 10))


#####  part 11 ::: base PSMC plot ----------

# retain all primary and bootstrap observations
p <- ggplot() +
  geom_step(data = bootstrap, aes(x = years, y = Ne, group = replicate), color = bootstrap_color, linewidth = 0.6, alpha = 0.15, direction = 'hv') +
  geom_step(data = primary, aes(x = years, y = Ne), color = primary_color, linewidth = 1.6, direction = 'hv') +
  scale_x_continuous(trans = x_trans, breaks = x_breaks, labels = x_labels, expand = expansion(mult = c(0, 0.02))) +
  labs(x = 'Time since present (years)', y = expression('Effective population size (' * "\u00D7" * 10^4 * ')')) +
  psmc_theme


#####  part 12 ::: complete plot - linear Ne axis ----------
p_linear <- p + scale_y_continuous(breaks = seq(0, 50, by = 10), labels = label_number(accuracy = 1), expand = expansion(mult = c(0, 0.02))) + coord_cartesian(xlim = c(10^3.5, max_year), ylim = c(0, 50), expand = F)
print(p_linear)


#####  part 13 ::: complete plot - logarithmic Ne axis ----------
p_log <- p +
  scale_y_log10(breaks = log_ybreaks, labels = label_log(base = 10), expand = expansion(mult = c(0.02, 0.02))) +
  coord_cartesian(xlim = c(10^3.5, max_year), ylim = c(log_ymin, log_ymax), expand = F)

print(p_log)


#####  part 14 ::: save figures ----------
ggsave(filename = file.path(plotdir, 'AMNH_21010_PSMC_bootstrap_full_linear.png'), plot = p_linear, width = 8, height = 6, dpi = 800)
ggsave(filename = file.path(plotdir, 'AMNH_21010_PSMC_bootstrap_full_log.png'), plot = p_log, width = 8, height = 6, dpi = 800)


#####  part 15 ::: save summary statistics ----------
write.csv(summary_table, file.path(datadir, 'PSMC_bootstrap_full_summary.csv'), row.names = F)
write.csv(bootstrap_peaks, file.path(datadir, 'PSMC_bootstrap_peak_estimates.csv'), row.names = F)
