#!/usr/bin/env Rscript
#
# Plot the PCA of 28 individuals (five largest autosomes) from pca_5chr.sh,
# as two separate files: PC1 vs PC2 and PC1 vs PC3.
#
# Input  (run from the working directory, e.g. /vol/storage/iparus)
#   pca_5chr_28/all28_pca.cov  covariance matrix from PCAngsd
#   pca_5chr_28/all28.bamlist  sample order (row i of the matrix = line i)
# Output
#   pca_5chr_28/pca_28_pc1_pc2.pdf      PC1 vs PC2
#   pca_5chr_28/pca_28_pc1_pc3.pdf      PC1 vs PC3
#   pca_5chr_28/pca_28_5chr_scores.tsv  PC scores per individual
#
# Base R only, no extra packages.

dir        <- "pca_5chr_28"

C    <- as.matrix(read.table(file.path(dir, "all28_pca.cov")))
bams <- readLines(file.path(dir, "all28.bamlist"))
stopifnot(nrow(C) == length(bams))
run <- sub("_.*", "", basename(bams))     # sample name = file name before the first "_"

# ---------- groups ----------
eh_minor <- c("SRR1793405", "SRR1793406", "SRR1793407", "SRR1793417",
              "SRR1793420", "SRR1793422", "SRR1793424", "SRR9656369")   # eastern Himalayas
ce_minor <- c("SRR1793437", "SRR1793438", "SRR1793439", "SRR1793442",
              "SRR1793445", "SRR9656355", "SRR9656357", "SRR9656367")   # Central/East China
eu_major <- c("SRR2961674", "SRR2961676", "SRR2961680", "SRR2961689",
              "SRR2961699", "SRR2961701", "SRR2961712", "SRR2961728")
as_major <- c("SRR1793428", "SRR1793430", "SRR1793432", "SRR1793435")

group <- ifelse(run %in% eh_minor, "minor_EH",
         ifelse(run %in% ce_minor, "minor_CE",
         ifelse(run %in% eu_major, "major_EU",
         ifelse(run %in% as_major, "major_AS", NA))))
if (any(is.na(group))) stop("no group for: ", paste(run[is.na(group)], collapse = ", "))

# colour-blind safe (Okabe-Ito); shape by species, fill by lineage
sty <- data.frame(
  group   = c("minor_EH", "minor_CE", "major_EU", "major_AS"),
  species = c("P. minor", "P. minor", "P. major", "P. major"),
  region  = c("eastern Himalayas", "Central/East China", "Europe", "Asia"),
  col     = c("#D55E00", "#E69F00", "#0072B2", "#56B4E9"),
  pch     = c(21, 21, 22, 22),
  stringsAsFactors = FALSE
)
idx <- match(group, sty$group)

# ---------- PCA ----------
e   <- eigen(C, symmetric = TRUE)
pve <- 100 * e$values / sum(e$values)
pcs <- e$vectors[, 1:4]
colnames(pcs) <- paste0("PC", 1:4)
# the sign of a PC is arbitrary; fix it so P. minor is positive on PC1
# and the eastern Himalayan group positive on PC2 and PC3
if (mean(pcs[grepl("minor", group), 1]) < 0) pcs[, 1] <- -pcs[, 1]
for (k in 2:3) if (mean(pcs[group == "minor_EH", k]) < 0) pcs[, k] <- -pcs[, k]

write.table(data.frame(sample = run, group = group, round(pcs, 5)),
            file.path(dir, "pca_28_5chr_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("variance explained (%):", round(pve[1:4], 1), "\n")

# italic species names in the legend
leg_labels <- lapply(seq_len(nrow(sty)), function(i)
  bquote(italic(.(sty$species[i])) * ", " * .(sty$region[i])))

# ---------- one file per panel, in the style of the original two-panel figure ----------
panel <- function(a, b) {
  pad <- function(v) { r <- range(v); r + c(-1, 1) * 0.08 * diff(r) }
  plot(pcs[, a], pcs[, b], type = "n", xlim = pad(pcs[, a]), ylim = pad(pcs[, b]),
       xlab = sprintf("PC%d (%.1f%%)", a, pve[a]),
       ylab = sprintf("PC%d (%.1f%%)", b, pve[b]),
       las = 1, bty = "l")
  points(pcs[, a], pcs[, b], pch = sty$pch[idx], bg = sty$col[idx],
         col = "white", lwd = 0.6, cex = 1.4)
}

draw_pca <- function(a, b, file) {
  pdf(file, width = 3.6, height = 3.7)
  layout(matrix(1:2, ncol = 1), heights = c(1, 0.24))
  par(mar = c(4, 4.5, 2, 1), mgp = c(2.6, 0.7, 0), cex = 0.8)
  panel(a, b)
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center", legend = as.expression(leg_labels), pch = sty$pch, pt.bg = sty$col,
         col = "white", pt.cex = 1.4, ncol = 2, bty = "n", cex = 0.95,
         x.intersp = 0.6, text.width = NA)
  invisible(dev.off())
  cat("written:", file, "\n")
}

draw_pca(1, 2, file.path(dir, "pca_28_pc1_pc2.pdf"))
draw_pca(1, 3, file.path(dir, "pca_28_pc1_pc3.pdf"))
