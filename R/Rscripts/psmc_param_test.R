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
