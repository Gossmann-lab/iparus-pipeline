#!/usr/bin/env Rscript
#
# One gene up close: the statistic in 5 kb windows (1 kb step) around a gene.
#
#   Rscript plot_gene_zoom.R                           MOV10L1, European-branch PBS
#                                                      (manuscript figure, panel b)
#   Rscript plot_gene_zoom.R fst_ce                    MOV10L1, FST CE vs Europe
#   Rscript plot_gene_zoom.R fst_pbs/pbs_eu NUP50      another gene
#
# The first argument is a results folder (fst_eh, fst_ce, fst_pbs/pbs_eu or
# fst_pbs/ehce), the second a gene name. For MOV10L1 the windows with
# European-branch PBS > 2 (18.5115-18.5275 Mb) are shaded; for other genes
# set SHADE below if wanted.
#
# Input  (run from the working directory, e.g. /vol/storage/iparus)
#   <dir>/windows_5kb.txt    5 kb windows, 1 kb step
#   <dir>/genes_ranked.csv   gene coordinates
#   <dir>/chromosomes.tsv    accession, name, length
#   <dir>/chr_fst.tsv        weighted value per chromosome (for the line)
#   <dir>/stat.txt           (fst_pbs folders only) axis label
# Output (in <dir>/)
#   zoom_<GENE>.pdf and zoom_<GENE>.png (300 dpi), 3.5 x 3.0 in
#
# Base R only, no extra packages.

args  <- commandArgs(trailingOnly = TRUE)
dir   <- if (length(args) >= 1) args[1] else "fst_pbs/pbs_eu"
GENE  <- if (length(args) >= 2) args[2] else "MOV10L1"
FLANK <- 2.2e5        # bp shown on each side of the gene
# interval to shade (window centres), or NULL for none; for MOV10L1 the
# windows with European-branch PBS > 2, as in the manuscript
SHADE <- if (GENE == "MOV10L1") c(18511500, 18527500) else NULL
MIN_SITES <- 2000     # windows with fewer sites are left out

COL_POINT <- "#4a4a4a"
COL_HL    <- "#c1553b"

# ---- data ---------------------------------------------------

chr <- read.delim(file.path(dir, "chromosomes.tsv"), header = FALSE,
                  col.names = c("acc", "name", "length"), stringsAsFactors = FALSE)

g  <- read.csv(file.path(dir, "genes_ranked.csv"), stringsAsFactors = FALSE)
gn <- g[g$gene == GENE, ][1, ]
if (is.na(gn$gene)) stop(GENE, " not found in ", file.path(dir, "genes_ranked.csv"))
chr_name <- chr$name[match(gn$chr, chr$acc)]

w <- read.table(file.path(dir, "windows_5kb.txt"), header = FALSE, skip = 1,
                stringsAsFactors = FALSE, fill = TRUE)
w <- w[w[, 1] != "region", 1:5]
names(w) <- c("region", "chr", "midPos", "Nsites", "value")
w$midPos <- as.numeric(w$midPos); w$Nsites <- as.numeric(w$Nsites)
w$value  <- pmax(as.numeric(w$value), 0)          # may be slightly negative
z <- w[w$chr == gn$chr & w$midPos > gn$start - FLANK & w$midPos < gn$end + FLANK &
       is.finite(w$value) & w$Nsites >= MIN_SITES, ]

cf <- read.delim(file.path(dir, "chr_fst.tsv"), stringsAsFactors = FALSE)
LINE <- if ("acc" %in% names(cf)) cf$fst[cf$acc == gn$chr][1] else NA   # weighted value across the chromosome
if (is.na(LINE)) LINE <- cf$fst[cf$name == chr_name][1]

# axis label and range: FST on 0-1, other statistics (stat.txt) scaled to the data
st <- file.path(dir, "stat.txt")
if (file.exists(st)) {
  YLAB <- readLines(st)[2]
  YLIM <- c(0, max(pretty(c(0, max(z$value)))))
} else {
  YLAB <- expression(italic(F)[ST])
  YLIM <- c(0, 1)
}

# ---- panel --------------------------------------------------

panel <- function() {
  par(mar = c(3.6, 4, 1.6, 1), cex.axis = 0.8, cex.lab = 0.9,
      mgp = c(2.3, 0.6, 0), tcl = -0.3, las = 1)
  plot(z$midPos / 1e6, z$value, type = "n", bty = "l",
       xlab = sprintf("chromosome %s (Mb)", chr_name), ylab = YLAB, ylim = YLIM)
  if (!is.null(SHADE))
    rect(SHADE[1] / 1e6, -1e3, SHADE[2] / 1e6, 1e3,
         col = adjustcolor(COL_HL, alpha.f = 0.10), border = NA)
  if (!is.na(LINE)) abline(h = LINE, col = "grey30", lwd = 0.8)
  points(z$midPos / 1e6, z$value, pch = 16, cex = 0.45,
         col = adjustcolor(COL_POINT, alpha.f = 0.8))
  yg <- 0.045 * YLIM[2]
  segments(gn$start / 1e6, yg, gn$end / 1e6, yg, lwd = 4, col = COL_HL, lend = 1)
  text(mean(c(gn$start, gn$end)) / 1e6, yg, GENE,
       pos = 3, offset = 0.35, cex = 0.7, font = 3, col = COL_HL)
}

stem <- file.path(dir, paste0("zoom_", GENE))
pdf(paste0(stem, ".pdf"), width = 3.5, height = 3.0, pointsize = 9); panel(); invisible(dev.off())
png(paste0(stem, ".png"), width = 3.5, height = 3.0, units = "in", res = 300, pointsize = 9); panel(); invisible(dev.off())

# ---- numbers for the caption --------------------------------

inside <- z[z$midPos >= gn$start & z$midPos <= gn$end, ]
cat(sprintf("%s, chromosome %s:%d-%d\n", GENE, chr_name, gn$start, gn$end))
cat(sprintf("gene value %.3f, local background %.3f, chromosome %.3f\n", gn$fst, gn$local, LINE))
cat(sprintf("5 kb windows over the gene: %d, range %.2f-%.2f\n",
            nrow(inside), min(inside$value), max(inside$value)))
cat(sprintf("windows shown: %d (>= %d sites), %.2f-%.2f Mb\n", nrow(z), MIN_SITES,
            min(z$midPos) / 1e6, max(z$midPos) / 1e6))
cat("written:", paste0(stem, c(".pdf", ".png")), sep = "\n  ")
