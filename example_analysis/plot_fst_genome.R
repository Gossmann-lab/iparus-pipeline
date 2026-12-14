#!/usr/bin/env Rscript
#
# Genome-wide plot of a scan from fst_lineage.sh or fst_pbs.sh, plus the
# candidate genes behind it.
#
#   Rscript plot_fst_genome.R fst_eh           FST, eastern Himalayas vs Europe (Fig. S1a)
#   Rscript plot_fst_genome.R fst_ce           FST, Central/East China vs Europe (Fig. S1b)
#   Rscript plot_fst_genome.R fst_pbs/pbs_eu   PBS, European branch (Fig. S2)
#   Rscript plot_fst_genome.R fst_pbs/ehce     FST, eastern Himalayas vs Central/East China
#
# Input  (run from the working directory, e.g. /vol/storage/iparus)
#   <dir>/chromosomes.tsv   accession, name, length
#   <dir>/windows_50kb.txt  50 kb windows, 10 kb step
#   <dir>/windows_5kb.txt    5 kb windows,  1 kb step
#   <dir>/genes_ranked.csv  genes with FST (or PBS), local background, excess
#   <dir>/chr_fst.tsv       weighted value per chromosome
#   <dir>/stat.txt          (fst_pbs folders only) axis label of the statistic
# Output (in <dir>/)
#   fst_genome_wide.pdf    genome-wide 50 kb windows; with ONLY_FOCAL = TRUE only
#                          the FOCAL gene is marked (as in the manuscript),
#                          otherwise the candidate genes are numbered
#   fst_candidates.pdf     page 1: each candidate's whole chromosome
#                          page 2: +-300 kb around each candidate gene
#   fst_candidates.tsv     the candidates side by side
#   fst_edge_genes.tsv     the top genes that lie at chromosome ends
#
# Candidates: the best gene (largest excess over local background) of each
# chromosome, among autosomal genes with >= 2000 sites that lie more than
# 1 Mb from either chromosome end. Genes nearer an end are left out because
# their local background has genes on one side only and chromosome ends are
# prone to assembly and mapping problems; the top ones are listed separately.
#
# 'rank' in the plots = rank among those genes (more than 1 Mb from an end).
#
# 'confined' = excess of the gene minus the largest excess among the other
# genes within 250 kb: high means the signal is the gene itself, near zero
# means a regional signal shared with its neighbours.
#
# Base R only, no extra packages.

args   <- commandArgs(trailingOnly = TRUE)
dir    <- if (length(args) >= 1) args[1] else "fst_pbs/pbs_eu"
N_TOP  <- 10      # candidate chromosomes
N_EDGE <- 10      # top genes at chromosome ends (listed in fst_edge_genes.tsv)
FOCAL  <- "MOV10L1"   # a gene to always add and highlight in orange; "" for none
ONLY_FOCAL <- TRUE    # TRUE: the genome-wide plot marks only FOCAL, by name (as in the
                      # manuscript); the candidate grids and tables still show all candidates
ZOOM   <- 3e5     # half-width of the zoom panels (bp)
NEAR   <- 2.5e5   # neighbourhood for the 'confined' score (bp)
EDGE   <- 1e6     # distance to a chromosome end that counts as 'end' (bp)

ORANGE <- "#D55E00"; BLUE <- "#0072B2"

# ---------- data ----------
chr <- read.delim(file.path(dir, "chromosomes.tsv"), header = FALSE,
                  col.names = c("acc", "name", "length"), stringsAsFactors = FALSE)
# order as 1, 1A, 2, 3, 4, 4A, 5, ..., 25LG1, 25LG2, ..., Z
num <- suppressWarnings(as.numeric(sub("^([0-9]+).*", "\\1", chr$name)))
num[is.na(num)] <- 1000
chr <- chr[order(num, sub("^[0-9]+", "", chr$name)), ]
GAP <- 0.004 * sum(as.numeric(chr$length))   # small gap between chromosomes on the plot
chr$start <- c(0, cumsum(as.numeric(chr$length) + GAP)[-nrow(chr)])
chr$mid   <- chr$start + chr$length / 2
G_LEN <- max(chr$start + chr$length)

read_win <- function(f) {
  w <- read.table(f, header = FALSE, skip = 1, fill = TRUE, stringsAsFactors = FALSE)
  w <- w[w[, 1] != "region", 1:5]
  names(w) <- c("region", "acc", "pos", "nsites", "fst")
  w$pos <- as.numeric(w$pos); w$nsites <- as.numeric(w$nsites)
  w$fst <- pmax(as.numeric(w$fst), 0)
  w[is.finite(w$fst), ]
}
w50 <- read_win(file.path(dir, "windows_50kb.txt"))
w50 <- w50[w50$nsites >= 20000, ]
w50$chr_i <- match(w50$acc, chr$acc)
w50 <- w50[!is.na(w50$chr_i), ]
w50 <- w50[order(w50$chr_i, w50$pos), ]
w50 <- w50[ave(w50$pos, w50$acc, FUN = seq_along) %% 5 == 1, ]   # non-overlapping
w50$x <- chr$start[w50$chr_i] + w50$pos
w5 <- read_win(file.path(dir, "windows_5kb.txt"))
w5 <- w5[w5$nsites >= 2000, ]

g <- read.csv(file.path(dir, "genes_ranked.csv"), stringsAsFactors = FALSE)
g$len_chr <- chr$length[match(g$chr, chr$acc)]
g$edge <- g$start < EDGE | (g$len_chr - g$end) < EDGE

# another statistic (fst_pbs.sh's ehce/ and pbs_eu/ folders): stat.txt holds its
# axis label and short label; without it the statistic is FST, on a 0-1 axis
STAT <- if (file.exists(file.path(dir, "stat.txt"))) readLines(file.path(dir, "stat.txt")) else NULL
YLAB  <- if (is.null(STAT)) expression(italic(F)[ST] ~ "(50 kb windows)") else STAT[1]
YLAB2 <- if (is.null(STAT)) expression(italic(F)[ST]) else STAT[2]

cfa <- read.delim(file.path(dir, "chr_fst.tsv"), stringsAsFactors = FALSE)
auto_fst <- cfa$fst[cfa$name == "autosomes"]
cf <- cfa[cfa$part == "all", ]

# ---------- candidates ----------
ga <- g[!is.na(g$excess) & g$chr_name != "Z", ]
ga$confined <- sapply(seq_len(nrow(ga)), function(i) {
  nb <- ga[ga$chr == ga$chr[i] & ga$gene != ga$gene[i] & abs(ga$mid - ga$mid[i]) <= NEAR, ]
  ga$excess[i] - if (nrow(nb)) max(nb$excess) else 0
})
ga$chr_fst <- cf$fst[match(ga$chr, cf$acc)]
ga <- ga[order(-ga$excess), ]

inner <- ga[!ga$edge, ]
if (nrow(inner) == 0) stop("no autosomal genes more than ", EDGE / 1e6, " Mb from a chromosome end in ", dir)
cand  <- inner[!duplicated(inner$chr), ]            # best interior gene per chromosome
cand  <- head(cand, N_TOP)
if (FOCAL %in% inner$gene && !(FOCAL %in% cand$gene))
  cand <- rbind(cand, inner[inner$gene == FOCAL, ][1, ])
cand$rank_inner <- match(cand$gene, inner$gene)      # rank among genes away from ends
edge_top <- head(ga[ga$edge, ], N_EDGE)

cols <- c("chr", "chr_fst", "gene", "start", "end", "rank_auto", "rank_inner",
          "fst", "local", "excess", "confined")
tab <- cand; tab$chr <- tab$chr_name
tab <- tab[, cols]
tab[, c("chr_fst", "fst", "local", "excess", "confined")] <-
  round(tab[, c("chr_fst", "fst", "local", "excess", "confined")], 3)
write.table(tab, file.path(dir, "fst_candidates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
et <- edge_top; et$chr <- et$chr_name
write.table(et[, c("chr", "gene", "start", "end", "rank_auto", "fst", "local", "excess")],
            file.path(dir, "fst_edge_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("candidates (genes more than", EDGE / 1e6, "Mb from a chromosome end):\n")
print(tab, row.names = FALSE)
cat(sprintf("\n%d of the top %d autosomal genes lie within %g Mb of a chromosome end\n",
            sum(head(ga$edge, 20)), 20, EDGE / 1e6))

# ---------- 1. genome-wide plot ----------
cand$x     <- chr$start[match(cand$chr, chr$acc)] + cand$mid
edge_top$x <- chr$start[match(edge_top$chr, chr$acc)] + edge_top$mid
cand <- cand[order(cand$x), ]
cand$num <- seq_len(nrow(cand))
is_focal <- cand$gene == FOCAL
only <- ONLY_FOCAL && any(is_focal)          # mark the focal gene alone

if (only) {
  pdf(file.path(dir, "fst_genome_wide.pdf"), width = 10, height = 3.9)
} else {
  pdf(file.path(dir, "fst_genome_wide.pdf"), width = 10, height = 5)
  layout(matrix(1:2, ncol = 1), heights = c(1, 0.3))
}
par(mar = c(3.6, 4.2, 1.2, 5.5), mgp = c(2.5, 0.6, 0), las = 1)
ytop <- if (is.null(STAT)) 1 else max(pretty(c(0, max(w50$fst, cand$fst))))
ymax <- if (is.null(STAT)) max(1.1, max(cand$fst) + 0.2) else 1.2 * ytop
pad  <- 0.01 * G_LEN
plot(w50$x / 1e6, w50$fst, pch = 16, cex = 0.25,
     col = ifelse(w50$chr_i %% 2 == 1, "grey35", "grey70"),
     xaxt = "n", yaxt = "n", xlab = "", ylab = YLAB,
     xlim = c(-pad, G_LEN + pad) / 1e6, ylim = c(0, ymax), xaxs = "i", bty = "l")
axis(2, at = if (is.null(STAT)) seq(0, 1, 0.2) else pretty(c(0, ytop)))
abline(h = auto_fst, lty = 2, col = "grey20")
mtext(sprintf("autosomes\n%.3f", auto_fst), side = 4, at = auto_fst, las = 1,
      line = 0.3, cex = 0.65, col = "grey20")
# chromosome labels in one row: chromosomes with a candidate gene first, then the
# rest from largest to smallest, each only where it does not touch a placed label;
# a candidate chromosome whose label would touch another goes one line lower
lab_x  <- chr$mid / 1e6
lab_hw <- strwidth(chr$name, cex = 0.7) / 2 + strwidth("0", cex = 0.7) * 0.3
row    <- rep(0L, nrow(chr))            # 0 = not labelled, 1 = main row, 2 = one line lower
is_cand <- chr$acc %in% (if (only) cand$chr[is_focal] else cand$chr)
fits <- function(i, r) { j <- which(row == r); length(j) == 0 || all(abs(lab_x[j] - lab_x[i]) - lab_hw[j] - lab_hw[i] >= 0) }
for (i in which(is_cand)[order(-chr$length[is_cand])])   row[i] <- if (fits(i, 1)) 1L else 2L
for (i in which(!is_cand)[order(-chr$length[!is_cand])]) if (fits(i, 1)) row[i] <- 1L
shown <- row > 0
for (r in 1:2) if (any(row == r))
  mtext(chr$name[row == r], side = 1, at = lab_x[row == r], line = c(0.2, 0.9)[r], cex = 0.7)
mtext("Chromosome", side = 1, line = 1.6)
if (only) {
  fg <- cand[is_focal, ][1, ]
  points(fg$x / 1e6, fg$fst, pch = 25, cex = 1.1, bg = ORANGE, col = ORANGE)
  text(fg$x / 1e6, fg$fst + 0.07 * ytop, fg$gene, font = 3, cex = 0.8, col = ORANGE, xpd = NA)
} else {
  points(cand$x / 1e6, cand$fst, pch = 25, cex = 0.95,
         bg = ifelse(is_focal, ORANGE, BLUE), col = ifelse(is_focal, ORANGE, BLUE))
  text(cand$x / 1e6, cand$fst + (0.06 + (cand$num %% 2) * 0.07) * ytop, cand$num,
       cex = 0.7, font = 2, col = ifelse(is_focal, ORANGE, "black"), xpd = NA)
  leg_txt <- sprintf("best gene of its chromosome, >%g Mb from an end", EDGE / 1e6)
  leg_col <- BLUE
  if (any(is_focal)) { leg_txt <- c(FOCAL, leg_txt); leg_col <- c(ORANGE, BLUE) }
  legend("top", bty = "n", cex = 0.7, horiz = TRUE, inset = c(0, -0.02),
         pch = 25, pt.bg = leg_col, col = leg_col, legend = leg_txt)
  par(mar = c(0, 4.2, 0, 5.5)); plot.new()
  key <- sprintf("%d  %s (chr %s, rank %d)", cand$num, cand$gene, cand$chr_name, cand$rank_inner)
  legend("topleft", legend = key, ncol = 3, bty = "n", cex = 0.7,
         text.col = ifelse(is_focal, ORANGE, "black"), x.intersp = 0.3)
}
invisible(dev.off())

# ---------- 2. candidate grids ----------
cand <- cand[order(cand$rank_inner), ]                # best first
n  <- nrow(cand); nc <- 2; nr <- ceiling(n / nc)

pdf(file.path(dir, "fst_candidates.pdf"), width = 7.2, height = 1.55 * nr + 0.5)

# page 1: whole chromosomes, 50 kb windows as points, gene marked
par(mfrow = c(nr, nc), mar = c(2.6, 3.4, 1.6, 0.6), mgp = c(1.6, 0.45, 0),
    las = 1, tcl = -0.25, oma = c(0, 0, 1.6, 0))
for (k in seq_len(n)) {
  cg <- cand[k, ]
  ww <- w50[w50$acc == cg$chr, ]
  f  <- cg$gene == FOCAL
  plot(ww$pos / 1e6, ww$fst, pch = 16, cex = 0.3, col = "grey45", ylim = c(0, ytop),
       xlab = sprintf("chr %s (Mb)", cg$chr_name), ylab = YLAB2,
       bty = "l", cex.axis = 0.7, cex.lab = 0.75)
  abline(h = cg$chr_fst, lty = 2, col = "grey20")
  points(cg$mid / 1e6, cg$fst, pch = 25, cex = 1, bg = if (f) ORANGE else BLUE, col = if (f) ORANGE else BLUE)
  title(sprintf("%s  (rank %d; excess %.2f, confined %.2f)", cg$gene, cg$rank_inner, cg$excess, cg$confined),
        adj = 0, font.main = if (f) 2 else 1, cex.main = 0.72, line = 0.4,
        col.main = if (f) ORANGE else "black")
}
mtext("Best gene per chromosome, away from chromosome ends: whole chromosome, 50 kb windows",
      outer = TRUE, adj = 0, cex = 0.8, line = 0.3)

# page 2: +-ZOOM around each gene, 5 kb windows as points, genes underneath
par(mfrow = c(nr, nc), mar = c(2.6, 3.4, 1.6, 0.6), mgp = c(1.6, 0.45, 0),
    las = 1, tcl = -0.25, oma = c(0, 0, 1.6, 0))
for (k in seq_len(n)) {
  cg <- cand[k, ]
  f  <- cg$gene == FOCAL
  lo <- max(0, cg$start - ZOOM); hi <- cg$end + ZOOM
  z  <- w5[w5$acc == cg$chr & w5$pos >= lo & w5$pos <= hi, ]
  z  <- z[seq(1, nrow(z), by = 5), ]                  # non-overlapping 5 kb windows
  ing <- z$pos >= cg$start & z$pos <= cg$end
  yz  <- if (is.null(STAT)) 1 else max(pretty(c(0, max(z$fst, cg$fst))))
  plot(z$pos / 1e6, z$fst, pch = 16, cex = 0.4, col = ifelse(ing, if (f) ORANGE else BLUE, "grey45"),
       xlim = c(lo, hi) / 1e6, ylim = c(-0.14, 1) * yz, yaxt = "n",
       xlab = sprintf("chr %s (Mb)", cg$chr_name), ylab = YLAB2,
       bty = "l", cex.axis = 0.7, cex.lab = 0.75)
  axis(2, at = pretty(c(0, yz), n = 2), cex.axis = 0.7)
  abline(h = cg$chr_fst, lty = 2, col = "grey20")
  nb <- g[g$chr == cg$chr & g$end >= lo & g$start <= hi, ]
  rect(nb$start / 1e6, -0.13 * yz, nb$end / 1e6, -0.07 * yz, border = NA,
       col = ifelse(nb$gene == cg$gene, if (f) ORANGE else BLUE, "grey70"))
  title(sprintf("%s  (gene %.2f vs local %.2f)", cg$gene, cg$fst, cg$local),
        adj = 0, font.main = if (f) 2 else 1, cex.main = 0.72, line = 0.4,
        col.main = if (f) ORANGE else "black")
}
mtext(sprintf("The same genes: +-%d kb, 5 kb windows; gene in colour, other genes in grey below", ZOOM / 1e3),
      outer = TRUE, adj = 0, cex = 0.8, line = 0.3)
invisible(dev.off())

cat("\nwritten:", file.path(dir, c("fst_genome_wide.pdf", "fst_candidates.pdf",
                                    "fst_candidates.tsv", "fst_edge_genes.tsv")), sep = "\n  ")
