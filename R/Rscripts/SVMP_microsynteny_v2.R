# ============================================================
#
# SVMP comparative microsynteny
# G. ussuriensis, C. adamanteus, C. gasperettii
#
# ============================================================

# clean workspace
rm(list = ls(all.names = T))
gc()

library(graphics)
library(grDevices)
library(utils)


##### 1. directories and plotting options ----------
datadir <- 'Rdata/toxin_microsynteny'
outdir <- 'Rplots'

dir.create(outdir, recursive = T, showWarnings = F)

species_order <- c('G_ussuriensis', 'C_adamanteus', 'C_gasperettii')
species_labels <- c('G. ussuriensis', 'C. adamanteus', 'C. gasperettii')

FLIP_SPECIES <- 'G_ussuriensis'

colors <- c('Flanking genes' = '#9FA6AD', 'SVMPs' = '#168A72')


##### 2. import the three local tables ----------
intervals <- read.delim(file.path(datadir, 'step11_2_svmp_intervals_provisional.tsv'), quote = '', comment.char = '', stringsAsFactors = F, na.strings = NULL)
genes <- read.delim(file.path(datadir, 'step5_4_eligibility.tsv'), quote = '', comment.char = '', stringsAsFactors = F, na.strings = NULL)
flanks <- read.delim(file.path(datadir, 'step5_1_flanks.tsv'), quote = '', comment.char = '', stringsAsFactors = F, na.strings = NULL)


##### 3. prepare one track per species ----------
make_track <- function(s) {
  q <- intervals[intervals$species == s, ]
  if (nrow(q) != 1) stop('Expected one SVMP interval for ', s)
  
  # retrieve included SVMP loci and flanking genes
  g <- subset(genes, species == s & family == 'SVMP' & map_use == 'include')
  ids <- c(q$left_id, q$right_id)
  h <- subset(flanks, species == s & family == 'SVMP' & seqid == q$seqid & gene_id %in% ids)
  
  # verify interval membership
  if (nrow(g) != q$loci || anyDuplicated(g$locus_id) || any(g$seqid != q$seqid)) stop('SVMP loci disagree with the interval for ', s)
  if (nrow(h) != 2 || !setequal(h$gene_id, ids)) stop('Missing or duplicated flanking genes for ', s)
  
  # combine SVMPs and flanking genes
  h <- h[match(ids, h$gene_id), ]
  cols <- c('start', 'end', 'strand')
  
  z <- rbind(g[cols], h[cols])
  z$label <- c(rep('SVMP', nrow(g)), q$left_marker, q$right_marker)
  z$plot_class <- ifelse(z$label == 'SVMP', 'SVMPs', 'Flanking genes')
  
  stopifnot(all(z$start >= q$panel_start & z$end <= q$panel_end & z$start <= z$end), all(z$strand %in% c('+', '-')))
  
  # reverse genomic coordinates and gene orientations
  flip <- s %in% FLIP_SPECIES
  
  z$a <- if (flip) q$panel_end - z$end + 1 else z$start - q$panel_start + 1
  z$b <- if (flip) q$panel_end - z$start + 1 else z$end - q$panel_start + 1
  z$forward <- if (flip) z$strand == '-' else z$strand == '+'
  
  # align DOCK5 at 0 and STC1 at 1
  centers <- (z$a + z$b) / 2
  origin <- centers[z$label == 'DOCK5']
  span <- centers[z$label == 'STC1'] - origin
  
  if (length(span) != 1 || span <= 0) stop('Check DOCK5 and STC1 for ', s)
  
  z$x1 <- (z$a - origin) / span
  z$x2 <- (z$b - origin) / span
  z[order(z$x1), ]
}

tracks <- lapply(species_order, make_track)
names(tracks) <- species_order


##### 4. set the text and line sizes ----------

# font sizes
species_pt <- 22
legend_pt <- 19
panel_pt <- 26

# chromosome backbone
backbone_col <- '#505050'
backbone_lwd <- 5

# plotting range
bounds <- lapply(tracks, function(z) c(min(z$x1) - 0.02, max(z$x2) + 0.02))
xr <- range(-0.04, 1.04, unlist(bounds))


##### 5. draw the figure ----------
draw_panel <- function() {
  old <- par(mar = rep(0, 4), family = 'sans', ps = 12, cex = 1, xaxs = 'i', yaxs = 'i', lend = 'butt', ljoin = 'mitre')
  on.exit(par(old))
  
  plot.new()
  plot.window(c(0, 355.6), c(0, 132.08))
  
  # reserve sufficient space for species names
  k <- min(1, par('pin')[1] / 10, par('pin')[2] / 4)
  
  label_cex <- k * species_pt / 12
  label_x <- 5 + max(strwidth(species_labels, font = 3, cex = label_cex))
  
  left <- label_x + 3
  xpos <- function(x) left + (349 - left) * (x - xr[1]) / diff(xr)
  
  # panel label
  text(4.2, 124, '(A)', adj = 0, font = 2, cex = k * panel_pt / 12)
  
  # draw individual species
  for (i in seq_along(tracks)) {
    z <- tracks[[i]]
    y <- c(100, 70, 40)[i]
    
    # species labels
    text(label_x, y, species_labels[i], adj = 1, font = 3, cex = label_cex, col = '#222222')
    
    # dark grey chromosome backbone
    segments(xpos(min(z$x1)), y, xpos(max(z$x2)), y, col = backbone_col, lwd = k * backbone_lwd)
    
    # gene arrows
    for (j in seq_len(nrow(z))) {
      
      a <- xpos(z$x1[j])
      b <- xpos(z$x2[j])
      
      tip <- min(1.3, b - a)
      xx <- c(a, b - tip, b, b - tip, a)
      
      if (!z$forward[j]) xx <- a + b - xx
      
      # flush arrowheads with black outlines
      polygon(xx, y + c(3, 3, 0, -3, -3), col = colors[z$plot_class[j]], border = 'black', lwd = 2 * k)
    }
  }
  
  # legend
  legend(177.8, 10, legend = names(colors), fill = colors, border = 'black', bty = 'n', horiz = TRUE, cex = k * legend_pt / 12, xjust = 0.5, yjust = 0.5)
}


##### 6. save figure ----------
prefix <- file.path(outdir, 'SVMP_microsynteny')
png(paste0(prefix, '.png'), width = 14, height = 5.2, units = 'in', res = 300, pointsize = 12, type = if (capabilities('cairo')) 'cairo' else getOption('bitmapType'))

tryCatch(draw_panel(), finally = dev.off())

# recalculate layout when resizing or zooming the RStudio plot pane
if (interactive()) recordGraphics(draw_panel(), list(), environment())


##### 7. Summarize plotted loci ----------
counts <- vapply(tracks, function(z) sum(z$plot_class == 'SVMPs'), integer(1))
plot_summary <- data.frame(species = species_order, reversed = species_order %in% FLIP_SPECIES, loci = counts, row.names = NULL)
print(plot_summary)

cat('Total SVMP loci', sum(counts), '\n')
cat('Figures saved in', normalizePath(outdir), '\n')

