#!/usr/bin/env bash
#
# Three-population comparison: eastern Himalayan P. minor (EH), central P. minor
# (CE) and European P. major (EU), using the SAF files and 2D-SFS already made by
#   bash fst_lineage.sh eh   -> fst_eh/
#   bash fst_lineage.sh ce   -> fst_ce/
# Run both of those first. This script only adds the EH vs CE 2D-SFS and then
# computes the three pairwise FSTs and the population branch statistic (PBS) on
# the sites covered in all three groups.
#
# PBS for a group = (T_ab + T_ac - T_bc) / 2, with T = -log(1 - FST): how much of
# the differentiation lies on that group's own branch. With one P. major group,
# PBS for EU is the branch between European P. major and the two P. minor
# lineages: high where both P. minor lineages differ from EU but not from each
# other. (It cannot separate change in P. major from change specific to these
# 8 European birds.)
#
# Output, in fst_pbs/
#   chromosomes.tsv        accession, name and length of each chromosome
#   ehce.2dsfs             genome-wide EH vs CE 2D-SFS
#   windows_50kb.txt       50 kb windows, 10 kb step: Fst01 (EH-CE), Fst02 (EH-EU),
#   windows_5kb.txt         5 kb windows,  1 kb step   Fst12 (CE-EU), PBS0 (EH), PBS1 (CE), PBS2 (EU)
#   chr_stats.tsv          weighted FST of each pair and PBS per chromosome and genome-wide
#   genes_all.csv          per gene: the three FSTs, the three PBS values, ranks
#   summary.txt            overview, top genes, and the genes discussed so far
#   ehce/  pbs_eu/         the same layout as fst_eh/ for EH vs CE FST and for EU PBS,
#                          so plot_fst_genome.R and plot_gene_zoom.R can plot them
#                          (Rscript plot_fst_genome.R fst_pbs/pbs_eu)
#
# Requires: ANGSD >= 0.941 (realSFS), R

set -euo pipefail

MAX_JOBS=8             # parallel realSFS jobs
SFS_THREADS=16         # threads for the per-chromosome 2D-SFS (one at a time)
WORKING_DIR="/vol/storage/iparus"
GFF="GCF_001522545.3_Parus_major1.1_genomic.gff"
EH=fst_eh; CE=fst_ce   # outputs of fst_lineage.sh
OUT="fst_pbs"
EDGE=1000000           # genes nearer than this to a chromosome end are flagged

cd "$WORKING_DIR"
mkdir -p "$OUT"/{sfs,fst,win,genes,logs}

for prog in realSFS Rscript; do
    command -v "$prog" >/dev/null 2>&1 || { echo "ERROR: $prog not in PATH"; exit 1; }
done

run_limited() {
    while (( $(jobs -rp | wc -l) >= MAX_JOBS )); do wait -n || true; done
    "$@" &
}

# ------------------------------------------------------------
# 1. Inputs from fst_eh/ and fst_ce/
# ------------------------------------------------------------

for f in "$EH/chromosomes.tsv" "$EH/genome.2dsfs" "$CE/genome.2dsfs"; do
    [[ -s "$f" ]] || { echo "ERROR: $f missing; run fst_lineage.sh eh and ce first"; exit 1; }
done
cmp -s "$EH/major.bamlist" "$CE/major.bamlist" \
    || { echo "ERROR: fst_eh and fst_ce used different European P. major birds"; exit 1; }
cp "$EH/chromosomes.tsv" "$OUT/chromosomes.tsv"
mapfile -t CHROMS < <(cut -f1 "$OUT/chromosomes.tsv")

saf_eh() { echo "$EH/saf/minor_$1.saf.idx"; }
saf_ce() { echo "$CE/saf/minor_$1.saf.idx"; }
saf_eu() { echo "$EH/saf/major_$1.saf.idx"; }
for c in "${CHROMS[@]}"; do
    for f in "$(saf_eh "$c")" "$(saf_ce "$c")" "$(saf_eu "$c")"; do
        [[ -s "$f" ]] || { echo "ERROR: $f missing"; exit 1; }
    done
done
echo "groups: EH (pop 0), CE (pop 1), EU (pop 2); chromosomes: ${#CHROMS[@]}"

# ------------------------------------------------------------
# 2. EH vs CE 2D-SFS per chromosome, summed into one genome-wide prior
#    (EH vs EU and CE vs EU are taken from fst_eh/ and fst_ce/)
# ------------------------------------------------------------

for c in "${CHROMS[@]}"; do
    [[ -s "$OUT/sfs/$c.2dsfs" ]] && continue
    realSFS "$(saf_eh "$c")" "$(saf_ce "$c")" \
        -P "$SFS_THREADS" > "$OUT/sfs/$c.2dsfs" 2> "$OUT/logs/sfs_$c.log"
done
awk '{for (i=1; i<=NF; i++) s[i]+=$i; if (NF>n) n=NF}
     END {for (i=1; i<=n; i++) printf "%s%s", s[i], (i<n ? " " : "\n")}' \
    "$OUT"/sfs/*.2dsfs > "$OUT/ehce.2dsfs"
echo "2D-SFS done"

# ------------------------------------------------------------
# 3. Three-population FST index and windows, per chromosome
#    -sfs order must match the pairs 0-1, 0-2, 1-2: EH-CE, EH-EU, CE-EU
# ------------------------------------------------------------

for c in "${CHROMS[@]}"; do
    [[ -s "$OUT/fst/$c.fst.idx" ]] && continue
    run_limited realSFS fst index \
        "$(saf_eh "$c")" "$(saf_ce "$c")" "$(saf_eu "$c")" \
        -sfs "$OUT/ehce.2dsfs" -sfs "$EH/genome.2dsfs" -sfs "$CE/genome.2dsfs" \
        -fstout "$OUT/fst/$c" > "$OUT/logs/fstindex_$c.log" 2>&1
done
wait

for c in "${CHROMS[@]}"; do
    [[ -s "$OUT/fst/$c.fst.idx" ]] || { echo "ERROR: no FST index for $c, see $OUT/logs/fstindex_$c.log"; exit 1; }
    realSFS fst stats2 "$OUT/fst/$c.fst.idx" -win 50000 -step 10000 > "$OUT/win/${c}_50kb.txt" 2>/dev/null
    realSFS fst stats2 "$OUT/fst/$c.fst.idx" -win 5000  -step 1000  > "$OUT/win/${c}_5kb.txt"  2>/dev/null
done
for w in 50kb 5kb; do
    first=1
    for c in "${CHROMS[@]}"; do
        if [[ $first -eq 1 ]]; then cat "$OUT/win/${c}_$w.txt"; first=0
        else tail -n +2 "$OUT/win/${c}_$w.txt"; fi
    done > "$OUT/windows_$w.txt"
done
echo "FST index and windows done"

# ------------------------------------------------------------
# 4. Per-site sums for each pair: per chromosome and per gene
#    fst print columns: chr pos a01 b01 a02 b02 a12 b12
# ------------------------------------------------------------

awk -F'\t' '
$3=="gene" && $1 ~ /^NC_/ {
    match($9,/gene=[^;]*/);         g = RSTART ? substr($9,RSTART+5,RLENGTH-5)  : "."
    match($9,/gene_biotype=[^;]*/); b = RSTART ? substr($9,RSTART+13,RLENGTH-13) : "."
    print $1"\t"$4"\t"$5"\t"g"\t"b
}' "$GFF" > "$OUT/genes.bed"

per_chrom_sums() {
    local c="$1"
    awk -v c="$c" '$1==c' "$OUT/genes.bed" > "$OUT/genes/$c.bed"
    realSFS fst print "$OUT/fst/$c.fst.idx" 2>/dev/null \
      | awk -v GENES="$OUT/genes/$c.bed" -v C="$c" \
            -v GOUT="$OUT/genes/$c.fst" -v SOUT="$OUT/genes/$c.sums" '
        BEGIN {
            FS="\t"; BIN=100000
            while ((getline line < GENES) > 0) {
                split(line, f, "\t"); n++
                s[n]=f[2]; e[n]=f[3]; nm[n]=f[4]; bt[n]=f[5]
                for (b = int(f[2]/BIN); b <= int(f[3]/BIN); b++) idx[b] = idx[b] " " n
            }
            close(GENES)
        }
        NF != 8 { print "ERROR: expected 8 columns from fst print, got " NF > "/dev/stderr"; exit 1 }
        {
            for (k=3; k<=8; k++) S[k] += $k; SN++
            key = int($2/BIN)
            if (!(key in idx)) next
            m = split(idx[key], cc, " ")
            for (i=1; i<=m; i++) {
                j = cc[i]
                if (j != "" && $2 >= s[j] && $2 <= e[j]) { for (k=3; k<=8; k++) G[j,k] += $k; N[j]++ }
            }
        }
        END {
            printf "%s\t%d", C, SN > SOUT
            for (k=3; k<=8; k++) printf "\t%.6f", S[k] > SOUT
            printf "\n" > SOUT
            for (j=1; j<=n; j++) if (N[j] > 0) {
                printf "%s\t%s\t%s\t%d\t%d\t%d", nm[j], bt[j], C, s[j], e[j], N[j] > GOUT
                for (k=3; k<=8; k++) printf "\t%.6f", G[j,k] > GOUT
                printf "\n" > GOUT
            }
        }' 2> "$OUT/logs/sums_$c.log"
}

for c in "${CHROMS[@]}"; do
    [[ -s "$OUT/genes/$c.sums" ]] && continue
    run_limited per_chrom_sums "$c"
done
wait
for c in "${CHROMS[@]}"; do
    [[ -s "$OUT/genes/$c.sums" ]] || { echo "ERROR: no per-site sums for $c, see $OUT/logs/sums_$c.log"; exit 1; }
done
{ printf 'gene\tbiotype\tchr\tstart\tend\tnsites\ta01\tb01\ta02\tb02\ta12\tb12\n'
  for c in "${CHROMS[@]}"; do [[ -f "$OUT/genes/$c.fst" ]] && cat "$OUT/genes/$c.fst"; done
} > "$OUT/gene_sums.txt"
cat "$OUT"/genes/*.sums > "$OUT/chr_sums.tsv"
echo "per-site sums done"

# ------------------------------------------------------------
# 5. FST and PBS per chromosome and per gene; genes ranked against their
#    local background (mean of genes within 1 Mb, excluding itself)
# ------------------------------------------------------------

Rscript - "$OUT" "$EDGE" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
OUT <- args[1]; EDGE <- as.numeric(args[2])
options(width = 250)
Tr  <- function(f) -log(1 - pmin(f, 0.999))
pbs <- function(f01, f02, f12) list(eh = (Tr(f01) + Tr(f02) - Tr(f12)) / 2,
                                    ce = (Tr(f01) + Tr(f12) - Tr(f02)) / 2,
                                    eu = (Tr(f02) + Tr(f12) - Tr(f01)) / 2)

chr <- read.delim(file.path(OUT, "chromosomes.tsv"), header = FALSE,
                  col.names = c("acc", "name", "length"), stringsAsFactors = FALSE)

# per chromosome
s <- read.delim(file.path(OUT, "chr_sums.tsv"), header = FALSE,
                col.names = c("acc", "nsites", "a01", "b01", "a02", "b02", "a12", "b12"))
s$name <- chr$name[match(s$acc, chr$acc)]
auto <- s[s$name != "Z", ]
tot <- data.frame(acc = c("all", "autosomes"), nsites = c(sum(s$nsites), sum(auto$nsites)),
                  a01 = c(sum(s$a01), sum(auto$a01)), b01 = c(sum(s$b01), sum(auto$b01)),
                  a02 = c(sum(s$a02), sum(auto$a02)), b02 = c(sum(s$b02), sum(auto$b02)),
                  a12 = c(sum(s$a12), sum(auto$a12)), b12 = c(sum(s$b12), sum(auto$b12)),
                  name = c("genome", "autosomes"))
cs <- rbind(s, tot)
cs$fst_ehce <- cs$a01 / cs$b01; cs$fst_eheu <- cs$a02 / cs$b02; cs$fst_ceeu <- cs$a12 / cs$b12
p <- pbs(cs$fst_ehce, cs$fst_eheu, cs$fst_ceeu)
cs$pbs_eh <- p$eh; cs$pbs_ce <- p$ce; cs$pbs_eu <- p$eu
cs$length_mb <- round(chr$length[match(cs$acc, chr$acc)] / 1e6, 1)
cs$part <- ifelse(cs$acc %in% c("all", "autosomes"), "total", "all")
stat_cols <- c("fst_ehce", "fst_eheu", "fst_ceeu", "pbs_eh", "pbs_ce", "pbs_eu")
write.table(cbind(cs[, c("name", "acc", "length_mb", "nsites")], round(cs[, stat_cols], 4)),
            file.path(OUT, "chr_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# per gene
g <- read.delim(file.path(OUT, "gene_sums.txt"), stringsAsFactors = FALSE)
g <- g[g$nsites >= 2000 & g$b01 > 0 & g$b02 > 0 & g$b12 > 0, ]
g$fst_ehce <- g$a01 / g$b01; g$fst_eheu <- g$a02 / g$b02; g$fst_ceeu <- g$a12 / g$b12
p <- pbs(g$fst_ehce, g$fst_eheu, g$fst_ceeu)
g$pbs_eh <- p$eh; g$pbs_ce <- p$ce; g$pbs_eu <- p$eu
g$chr_name <- chr$name[match(g$chr, chr$acc)]
g$mid <- (g$start + g$end) / 2
len <- chr$length[match(g$chr, chr$acc)]
g$edge <- g$start < EDGE | (len - g$end) < EDGE

rank_by <- function(g, v) {          # local background, excess and ranks for statistic v
  loc <- rep(NA_real_, nrow(g))
  for (ch in unique(g$chr)) {
    i <- which(g$chr == ch); m <- g$mid[i]; f <- g[[v]][i]
    for (k in seq_along(i)) {
      near <- abs(m - m[k]) <= 1e6; near[k] <- FALSE
      if (sum(near) >= 3) loc[i[k]] <- mean(f[near])
    }
  }
  ex <- g[[v]] - loc
  ok <- !is.na(ex); isauto <- ok & g$chr_name != "Z"; isinner <- isauto & !g$edge
  o <- order(-ex)
  r_auto <- r_inner <- rep(NA_integer_, nrow(g))
  r_auto[o[isauto[o]]]   <- seq_len(sum(isauto))
  r_inner[o[isinner[o]]] <- seq_len(sum(isinner))
  data.frame(local = loc, excess = ex, rank_auto = r_auto, rank_inner = r_inner)
}
for (v in c("fst_ehce", "pbs_eu")) {
  r <- rank_by(g, v); names(r) <- paste0(names(r), "_", v); g <- cbind(g, r)
}
g <- g[order(g$rank_auto_pbs_eu), ]
keep <- c("gene", "biotype", "chr", "chr_name", "start", "end", "mid", "nsites", "edge", stat_cols,
          grep("_(fst_ehce|pbs_eu)$", names(g), value = TRUE))
write.csv(g[, keep], file.path(OUT, "genes_all.csv"), row.names = FALSE)

# plot-ready folders, same layout as fst_eh/ (the statistic goes in the 'fst' column)
for (v in c("fst_ehce", "pbs_eu")) {
  d <- file.path(OUT, c(fst_ehce = "ehce", pbs_eu = "pbs_eu")[v]); dir.create(d, showWarnings = FALSE)
  file.copy(file.path(OUT, "chromosomes.tsv"), d, overwrite = TRUE)
  col <- c(fst_ehce = "Fst01", pbs_eu = "PBS2")[v]
  for (w in c("50kb", "5kb")) {
    x <- read.delim(file.path(OUT, paste0("windows_", w, ".txt")), stringsAsFactors = FALSE)
    write.table(x[, c("region", "chr", "midPos", "Nsites", col)], file.path(d, paste0("windows_", w, ".txt")),
                sep = "\t", quote = FALSE, row.names = FALSE)
  }
  gg <- data.frame(gene = g$gene, biotype = g$biotype, chr = g$chr, start = g$start, end = g$end,
                   nsites = g$nsites, fst = g[[v]], chr_name = g$chr_name, mid = g$mid,
                   local = g[[paste0("local_", v)]], excess = g[[paste0("excess_", v)]],
                   rank_auto = g[[paste0("rank_auto_", v)]], rank_inner = g[[paste0("rank_inner_", v)]])
  write.csv(gg[order(gg$rank_auto), ], file.path(d, "genes_ranked.csv"), row.names = FALSE)
  write.table(data.frame(name = cs$name, acc = cs$acc, part = cs$part, length_mb = cs$length_mb,
                         nsites = cs$nsites, fst = cs[[v]]),
              file.path(d, "chr_fst.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  if (v == "pbs_eu") writeLines(c("PBS, EU branch (50 kb windows)", "PBS"), file.path(d, "stat.txt"))
  else               writeLines(c("FST, EH vs CE (50 kb windows)", "FST"), file.path(d, "stat.txt"))
}

# summary
r3 <- function(x) round(x, 3)
show <- function(x) {
  x <- x[, c("gene", "chr_name", "start", "nsites", stat_cols, "rank_inner_pbs_eu", "rank_inner_fst_ehce")]
  x[, stat_cols] <- r3(x[, stat_cols]); names(x) <- sub("rank_inner_", "inner_", names(x)); x
}
sink(file.path(OUT, "summary.txt"), split = TRUE)
cat("groups: EH = eastern Himalayan P. minor, CE = central P. minor, EU = European P. major (8 each)\n")
cat("sites covered in all three groups only\n\n")
tt <- cs[cs$part == "total", c("name", "nsites", stat_cols)]; tt[, stat_cols] <- r3(tt[, stat_cols])
print(tt, row.names = FALSE)
cat("\nper chromosome (by PBS for EU, highest first):\n")
cc <- cs[cs$part == "all", c("name", "length_mb", stat_cols)]; cc[, stat_cols] <- r3(cc[, stat_cols])
print(cc[order(-cc$pbs_eu), ], row.names = FALSE)
inner <- g[!is.na(g$rank_inner_pbs_eu), ]
cat(sprintf("\nautosomal genes >= 2000 sites, > %g Mb from a chromosome end: %d\n", EDGE / 1e6, nrow(inner)))
cat("\ntop 20 by PBS for EU (excess over local background):\n")
print(show(inner[order(inner$rank_inner_pbs_eu), ][1:min(20, nrow(inner)), ]), row.names = FALSE)
cat("\ntop 20 by EH vs CE FST (excess over local background):\n")
i2 <- g[!is.na(g$rank_inner_fst_ehce), ]
print(show(i2[order(i2$rank_inner_fst_ehce), ][1:min(20, nrow(i2)), ]), row.names = FALSE)
cat("\ngenes discussed so far:\n")
print(show(g[g$gene %in% c("SMARCD3", "ABCF2", "CHPF2", "MOV10L1", "MLC1", "PANX2", "GAS2",
                           "SLC17A6", "LOC117244665", "LOC107214105"), ]), row.names = FALSE)
sink()
RSCRIPT

echo
echo "Done. Results in $OUT/ (start with summary.txt)."
