###########  plot time-calibrated VertLife phylogeny

# clear working env
rm(list = ls(all.names = T))
gc()

# load packages
library(ape)
library(phangorn)
library(ggtree)
library(ggplot2)
library(dplyr)


#############   prepare data

#####  part 1 ::: paths and settings ----------
datadir <- '//wsl.localhost/Ubuntu/home/yshin/Gloydius_ussuriensis_genome_assembly/R/Rdata/synteny'
plotdir <- '//wsl.localhost/Ubuntu/home/yshin/Gloydius_ussuriensis_genome_assembly/R/Rplots'

dir.create(datadir, recursive = T, showWarnings = F)
dir.create(plotdir, recursive = T, showWarnings = F)

tree_file <- file.path(datadir, 'vertlife_tree.nex')
if (!file.exists(tree_file)) stop('Missing tree file: ', tree_file)


#####  part 2 ::: define target taxa ----------
target_species <- c('Gloydius_ussuriensis',
                    'Gloydius_shedaoensis',
                    'Crotalus_adamanteus',
                    'Bothrops_insularis',
                    'Vipera_berus',
                    'Cerastes_gasperettii',
                    'Naja_naja',
                    'Elaphe_schrenckii',
                    'Candoia_aspera',
                    'Xenopeltis_unicolor',
                    'Argyrophis_diardii')


#####  part 3 ::: load VertLife trees ----------

# determine input format
header <- readLines(tree_file, n = 10, warn = F)

if (any(grepl('#NEXUS', header, ignore.case = T))) {
  trees <- read.nexus(tree_file)
} else {
  trees <- read.tree(tree_file)
}

if (inherits(trees, 'phylo')) {
  trees <- structure(list(trees), class = 'multiPhylo')
}

cat('Number of trees loaded:', length(trees), '\n')
cat('Number of tips in first tree:', Ntip(trees[[1]]), '\n')


#####  part 4 ::: standardize species names ----------
for (i in seq_along(trees)) {
  trees[[i]]$tip.label <- gsub(' ', '_', trees[[i]]$tip.label)
}

# manually resolve verified taxonomic synonyms here, if needed
# names = VertLife names; values = current names
synonym_map <- c()

if (length(synonym_map) > 0) {
  for (i in seq_along(trees)) {
    idx <- match(trees[[i]]$tip.label, names(synonym_map))
    matched <- !is.na(idx)
    
    trees[[i]]$tip.label[matched] <- unname(synonym_map[idx[matched]])
  }
}

# inspect species matching
species_check <- data.frame(species = target_species, present = target_species %in% trees[[1]]$tip.label)
print(species_check, row.names = F)

missing_species <- setdiff(target_species, trees[[1]]$tip.label)

if (length(missing_species) > 0) {
  stop('Missing species: ', paste(missing_species, collapse = ', '))
}


#####  part 5 ::: prune trees ----------
trees_pruned <- lapply(trees, function(tr) {
  
  if (anyDuplicated(tr$tip.label)) stop('Duplicated tip labels')
  
  if (!all(target_species %in% tr$tip.label)) {
    stop('Target species missing from a tree')
  }
  
  keep.tip(tr, target_species)
})

class(trees_pruned) <- 'multiPhylo'

cat('Number of pruned trees:', length(trees_pruned), '\n')
cat('Number of retained species:', Ntip(trees_pruned[[1]]), '\n')

# check whether all trees are rooted and ultrametric
rooted_check <- vapply(trees_pruned, is.rooted, logical(1))
ultrametric_check <- vapply(trees_pruned, function(tr) is.ultrametric(tr, tol = 1e-5), logical(1))

cat('Rooted trees:', sum(rooted_check), '/', length(trees_pruned), '\n')
cat('Ultrametric trees:', sum(ultrametric_check), '/', length(trees_pruned), '\n')

if (!all(rooted_check)) stop('Unrooted trees detected')
if (!all(ultrametric_check)) stop('Non-ultrametric trees detected')



#############   summarize phylogenetic distribution

#####  part 6 ::: maximum clade credibility topology ----------
tree_mcc <- maxCladeCred(trees_pruned)
tree_mcc <- ladderize(tree_mcc, right = F)

ntip <- Ntip(tree_mcc)
internal_nodes <- seq.int(ntip + 1, ntip + tree_mcc$Nnode)

# obtain descendant species for each MCC node
node_clades <- lapply(internal_nodes, function(node) {
  
  descendants <- phangorn::Descendants(tree_mcc, node, type = 'tips')[[1]]
  
  tree_mcc$tip.label[descendants]
})


#####  part 7 ::: summarize divergence times ----------

# obtain node ages measured backward from the present
get_node_ages <- function(tr) {
  
  depths <- node.depth.edgelength(tr)
  tree_height <- max(depths[seq_len(Ntip(tr))])
  
  tree_height - depths
}

# calculate MRCA ages and exact clade occurrence
# for each MCC node across the sampled trees
node_summary <- lapply(seq_along(internal_nodes), function(i) {
  
  taxa <- node_clades[[i]]
  
  ages <- numeric(length(trees_pruned))
  clade_present <- logical(length(trees_pruned))
  
  for (j in seq_along(trees_pruned)) {
    
    tr <- trees_pruned[[j]]
    
    mrca <- getMRCA(tr, taxa)
    
    ages[j] <- get_node_ages(tr)[mrca]
    
    descendants <- phangorn::Descendants(tr, mrca, type = 'tips')[[1]]
    
    clade_present[j] <- setequal(tr$tip.label[descendants], taxa)
  }
  
  data.frame(node = internal_nodes[i],
             n_species = length(taxa),
             species = paste(sort(taxa), collapse = '; '),
             clade_frequency = mean(clade_present),
             age_mean = mean(ages),
             age_median = median(ages),
             age_lower = unname(quantile(ages, 0.025)),
             age_upper = unname(quantile(ages, 0.975)))
})

node_summary <- bind_rows(node_summary)

print(node_summary %>% dplyr::select(node, n_species, clade_frequency, age_median, age_lower, age_upper), row.names = F)


#####  part 8 ::: reconstruct median-age chronogram ----------
tree_final <- tree_mcc

node_ages <- numeric(ntip + tree_final$Nnode)
node_ages[node_summary$node] <- node_summary$age_median

# branch length = parent age - child age
tree_final$edge.length <- node_ages[tree_final$edge[, 1]] - node_ages[tree_final$edge[, 2]]

if (any(tree_final$edge.length < -1e-8)) {
  stop('Negative branch lengths detected')
}

tree_final$edge.length <- pmax(tree_final$edge.length, 0)
tree_final$root.edge <- NULL
tree_final$node.label <- NULL

if (!is.ultrametric(tree_final, tol = 1e-5)) {
  stop('Final tree is not ultrametric')
}

root_age <- max(node_ages)

cat('\nEstimated root age:', round(root_age, 2), 'Ma\n')



#############   prepare phylogeny plot

#####  part 9 ::: prepare plot data and time axis ----------

# prepare tree for plotting
tree_plot <- tree_final

# replace underscores with spaces for species labels
tree_plot$tip.label <- gsub('_', ' ', tree_plot$tip.label)

# generate base phylogeny
p_base <- ggtree(tree_plot, linewidth = 0.7)

# obtain internal node coordinates
node_plot <- p_base$data %>%
  filter(!isTip) %>%
  left_join(node_summary, by = 'node') %>%
  mutate(age_label = sprintf('%.1f', age_median),
         xmin = root_age - age_upper,
         xmax = root_age - age_lower)

# obtain tip coordinates
tip_plot <- p_base$data %>%
  filter(isTip) %>%
  mutate(highlight = label == 'Gloydius ussuriensis')


# time axis breaks
axis_interval <- 40

age_breaks <- seq(0, ceiling(root_age / axis_interval) * axis_interval, by = axis_interval)
axis_breaks <- root_age - age_breaks

# time axis labels
axis_labels <- ifelse(age_breaks == 0, '0 Ma', as.character(age_breaks))

# vertical positions of time axis components
axis_y <- 0.25
axis_tick_y <- 0.10
axis_label_y <- -0.20

# time axis appearance
axis_linewidth <- 0.5
axis_text_size <- 5

# plot limits
x_min <- min(axis_breaks, node_plot$xmin, 0) - root_age * 0.04
x_max <- root_age * 1.04

y_min <- -0.55
y_max <- max(tip_plot$y) + 0.5


#####  part 10 ::: plot phylogeny ----------
p <- p_base +
  
  # horizontal time axis
  annotate('segment', x = min(axis_breaks), xend = root_age,
           y = axis_y, yend = axis_y, linewidth = axis_linewidth, color = 'black') +
  
  # time axis ticks
  annotate('segment', x = axis_breaks, xend = axis_breaks,
           y = axis_y, yend = axis_tick_y, linewidth = axis_linewidth, color = 'black') +
  
  # time axis labels
  annotate('text', x = axis_breaks, y = axis_label_y,
           label = axis_labels, size = axis_text_size, color = 'black') +
  
  # plot limits
  scale_x_continuous(expand = expansion(mult = 0)) +
  coord_cartesian(xlim = c(x_min, x_max), ylim = c(y_min, y_max), clip = 'off', expand = F) +
  
  # remove conventional axes
  theme_tree() +
  theme(plot.margin = margin(15, 20, 10, 15))

print(p)


#####  part 13 ::: save plots ----------
ggsave(file.path(plotdir, 'vertlife_phylogeny.png'), p, width = 3, height = 7, units = 'in', dpi = 600)
