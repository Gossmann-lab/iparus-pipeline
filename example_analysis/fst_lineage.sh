#!/usr/bin/env bash
#
# Genome-wide divergence between one P. minor lineage and European
# P. major, using alignments retrieved from IPARUS.
#
# Run once per lineage:
#   bash fst_lineage.sh eh    eastern Himalayas (8 males)  -> fst_eh/
#   bash fst_lineage.sh ce    Central/East China (8 males) -> fst_ce/
#
# Groups follow Qu et al. (2015). Both runs use the same 8 European
# P. major males, so the second run reuses the European SAF files of
# the first (linked, not copied); otherwise they are computed here.
#
# Output, in fst_eh/ or fst_ce/
#   chromosomes.tsv        accession, name and length of each chromosome
#   genome.2dsfs           genome-wide 2D-SFS (sum over chromosomes)
#   chr_fst.tsv            weighted FST per chromosome and genome-wide
#   windows_50kb.txt       50 kb windows, 10 kb step
#   windows_5kb.txt         5 kb windows,  1 kb step
#   fst_per_gene.txt       FST within annotated gene bounds
#   genes_ranked.csv       genes ranked by excess over local background,
#                          with rank among all autosomal genes (rank_auto) and
#                          among genes >1 Mb from a chromosome end (rank_inner)
#   ranking_summary.txt    overview, top genes and MOV10L1
#
# Requires: ANGSD >= 0.941 (angsd, realSFS), samtools, R

set -euo pipefail

LINEAGE="${1:-}"
case "$LINEAGE" in
    eh|ce) ;;
    *) echo "usage: bash fst_lineage.sh eh|ce"; exit 1 ;;
esac

MAX_JOBS=8             # parallel ANGSD / realSFS jobs
THREADS_PER_JOB=2      # threads per job
SFS_THREADS=16         # threads for the per-chromosome 2D-SFS (one at a time)
WORKING_DIR="/vol/storage/iparus"
REF="GCF_001522545.3_Parus_major1.1_genomic.fna"
GFF="GCF_001522545.3_Parus_major1.1_genomic.gff"
OUT="fst_$LINEAGE"
MIN_LEN=100000         # skip any NC_ sequence shorter than this (mitogenome)
EDGE=1000000           # genes nearer than this to a chromosome end are flagged

cd "$WORKING_DIR"
mkdir -p "$OUT"/{saf,sfs,fst,win,genes,logs}

for prog in angsd realSFS samtools Rscript; do
    command -v "$prog" >/dev/null 2>&1 || { echo "ERROR: $prog not in PATH"; exit 1; }
done
[[ -f "${REF}.fai" ]] || samtools faidx "$REF"

run_limited() {
    while (( $(jobs -rp | wc -l) >= MAX_JOBS )); do wait -n || true; done
    "$@" &
}

# ------------------------------------------------------------
# 1. Chromosomes and samples
# ------------------------------------------------------------

grep '^>NC_' "$REF" | grep 'chromosome' \
  | sed -E 's/^>([^ ]+) .*chromosome ([^,]+),.*/\1\t\2/' > "$OUT/chr_names.tmp"
awk -v min="$MIN_LEN" 'NR==FNR {len[$1]=$2; next}
     ($1 in len) && len[$1] >= min {print $1"\t"$2"\t"len[$1]}' \
     "${REF}.fai" "$OUT/chr_names.tmp" > "$OUT/chromosomes.tsv"
rm "$OUT/chr_names.tmp"
mapfile -t CHROMS < <(cut -f1 "$OUT/chromosomes.tsv")
[[ ${#CHROMS[@]} -gt 0 ]] || { echo "ERROR: no chromosomes found in $REF"; exit 1; }
echo "lineage: $LINEAGE; chromosomes: ${#CHROMS[@]}"

if [[ "$LINEAGE" == "eh" ]]; then
cat > "$OUT/minor.bamlist" <<'EOF'
bams/SRR1793405_sorted_dedup.bam
bams/SRR1793406_sorted_dedup.bam
bams/SRR1793407_sorted_dedup.bam
bams/SRR1793417_sorted_dedup.bam
bams/SRR1793420_sorted_dedup.bam
bams/SRR1793422_sorted_dedup.bam
bams/SRR1793424_sorted_dedup.bam
bams/SRR9656369_sorted_dedup.bam
EOF
else
cat > "$OUT/minor.bamlist" <<'EOF'
bams/SRR1793437_sorted_dedup.bam
bams/SRR1793438_sorted_dedup.bam
bams/SRR1793439_sorted_dedup.bam
bams/SRR1793442_sorted_dedup.bam
bams/SRR1793445_sorted_dedup.bam
bams/SRR9656355_sorted_dedup.bam
bams/SRR9656357_sorted_dedup.bam
bams/SRR9656367_sorted_dedup.bam
EOF
fi

cat > "$OUT/major.bamlist" <<'EOF'
bams/SRR2961674_sorted_dedup.bam
bams/SRR2961676_sorted_dedup.bam
bams/SRR2961680_sorted_dedup.bam
bams/SRR2961689_sorted_dedup.bam
bams/SRR2961699_sorted_dedup.bam
bams/SRR2961701_sorted_dedup.bam
bams/SRR2961712_sorted_dedup.bam
bams/SRR2961728_sorted_dedup.bam
EOF

for grp in minor major; do
    while read -r bam; do
        [[ -f "$bam" ]] || { echo "ERROR: $bam not found"; exit 1; }
        [[ -f "$bam.bai" || -f "${bam%.bam}.bai" ]] || samtools index "$bam"
    done < "$OUT/$grp.bamlist"
done

# reuse the European P. major SAF files of the other lineage's run, only if
# they were made from the same 8 birds
OTHER=$([[ "$LINEAGE" == "eh" ]] && echo fst_ce || echo fst_eh)
if [[ -f "$OTHER/major.bamlist" ]] && cmp -s "$OTHER/major.bamlist" "$OUT/major.bamlist"; then
    n=0
    for c in "${CHROMS[@]}"; do
        [[ -s "$OTHER/saf/major_$c.saf.idx" ]] || continue
        for ext in saf.idx saf.gz saf.pos.gz arg; do
            src="$OTHER/saf/major_$c.$ext"
            [[ -e "$src" ]] && ln -sf "$(readlink -f "$src")" "$OUT/saf/major_$c.$ext"
        done
        n=$((n + 1))
    done
    if (( n > 0 )); then echo "reusing European P. major SAF files from $OTHER/saf ($n chromosomes)"; fi
fi

# ------------------------------------------------------------
# 2. Site allele frequency likelihoods, per chromosome and group
# ------------------------------------------------------------

for c in "${CHROMS[@]}"; do
    for grp in minor major; do
        [[ -s "$OUT/saf/${grp}_$c.saf.idx" ]] && continue
        run_limited angsd \
            -bam "$OUT/$grp.bamlist" \
            -ref "$REF" -anc "$REF" \
            -r "$c" \
            -out "$OUT/saf/${grp}_$c" \
            -nThreads "$THREADS_PER_JOB" \
            -GL 2 -doSaf 1 -doMajorMinor 1 -doMaf 1 -doCounts 1 \
            -minMapQ 30 -minQ 20 -minInd 6 \
            -remove_bads 1 -uniqueOnly 1 -only_proper_pairs 1 \
            -skipTriallelic 1 \
            > "$OUT/logs/angsd_${grp}_$c.log" 2>&1
    done
done
wait

for c in "${CHROMS[@]}"; do
    for grp in minor major; do
        [[ -s "$OUT/saf/${grp}_$c.saf.idx" ]] \
          || { echo "ERROR: no SAF for $grp $c, see $OUT/logs/angsd_${grp}_$c.log"; exit 1; }
    done
done
echo "SAF done"

# ------------------------------------------------------------
# 3. 2D-SFS per chromosome, summed into one genome-wide prior
# ------------------------------------------------------------

for c in "${CHROMS[@]}"; do
    [[ -s "$OUT/sfs/$c.2dsfs" ]] && continue
    realSFS "$OUT/saf/minor_$c.saf.idx" "$OUT/saf/major_$c.saf.idx" \
        -P "$SFS_THREADS" > "$OUT/sfs/$c.2dsfs" 2> "$OUT/logs/sfs_$c.log"
done

awk '{for (i=1; i<=NF; i++) s[i]+=$i; if (NF>n) n=NF}
     END {for (i=1; i<=n; i++) printf "%s%s", s[i], (i<n ? " " : "\n")}' \
    "$OUT"/sfs/*.2dsfs > "$OUT/genome.2dsfs"

# ------------------------------------------------------------
# 4. FST index and windows, per chromosome
# ------------------------------------------------------------

for c in "${CHROMS[@]}"; do
    [[ -s "$OUT/fst/$c.fst.idx" ]] && continue
    run_limited realSFS fst index \
        "$OUT/saf/minor_$c.saf.idx" "$OUT/saf/major_$c.saf.idx" \
        -sfs "$OUT/genome.2dsfs" -fstout "$OUT/fst/$c" \
        > "$OUT/logs/fstindex_$c.log" 2>&1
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

# ------------------------------------------------------------
# 5. Per-site sums: weighted FST per chromosome and per gene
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
        {
            SA += $3; SB += $4; SN++
            key = int($2/BIN)
            if (!(key in idx)) next
            m = split(idx[key], cc, " ")
            for (i=1; i<=m; i++) {
                j = cc[i]
                if (j != "" && $2 >= s[j] && $2 <= e[j]) { A[j] += $3; B[j] += $4; N[j]++ }
            }
        }
        END {
            printf "%s\tall\t%.6f\t%.6f\t%d\n", C, SA, SB, SN > SOUT
            for (j=1; j<=n; j++)
                if (N[j] > 0 && B[j] > 0)
                    printf "%s\t%s\t%s\t%d\t%d\t%d\t%.6f\n", nm[j], bt[j], C, s[j], e[j], N[j], A[j]/B[j] > GOUT
        }'
}

for c in "${CHROMS[@]}"; do
    [[ -s "$OUT/genes/$c.sums" ]] && continue
    run_limited per_chrom_sums "$c"
done
wait

for c in "${CHROMS[@]}"; do
    [[ -s "$OUT/genes/$c.sums" ]] || { echo "ERROR: no per-site sums for $c"; exit 1; }
done

{ printf 'gene\tbiotype\tchr\tstart\tend\tnsites\tfst\n'
  for c in "${CHROMS[@]}"; do [[ -f "$OUT/genes/$c.fst" ]] && cat "$OUT/genes/$c.fst"; done
} > "$OUT/fst_per_gene.txt"
cat "$OUT"/genes/*.sums > "$OUT/chr_sums.tsv"

# ------------------------------------------------------------
# 6. Weighted FST per chromosome, and genes ranked against their
#    local background (mean FST of genes within 1 Mb, excluding itself)
# ------------------------------------------------------------

Rscript - "$OUT" "$EDGE" "$LINEAGE" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
OUT  <- args[1]; EDGE <- as.numeric(args[2]); LIN <- args[3]

chr <- read.delim(file.path(OUT, "chromosomes.tsv"), header = FALSE,
                  col.names = c("acc", "name", "length"), stringsAsFactors = FALSE)
s <- read.delim(file.path(OUT, "chr_sums.tsv"), header = FALSE,
                col.names = c("acc", "part", "A", "B", "nsites"), stringsAsFactors = FALSE)
s$name <- chr$name[match(s$acc, chr$acc)]
s$fst  <- s$A / s$B
auto <- s[s$name != "Z", ]
tot  <- data.frame(acc = c("all", "autosomes"), part = "total",
                   A = c(sum(s$A), sum(auto$A)), B = c(sum(s$B), sum(auto$B)),
                   nsites = c(sum(s$nsites), sum(auto$nsites)), name = c("genome", "autosomes"))
tot$fst <- tot$A / tot$B
out <- rbind(s[order(-s$fst), ], tot)
out$length_mb <- round(chr$length[match(out$acc, chr$acc)] / 1e6, 1)
write.table(out[, c("name", "acc", "part", "length_mb", "nsites", "fst")],
            file.path(OUT, "chr_fst.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

g <- read.delim(file.path(OUT, "fst_per_gene.txt"), stringsAsFactors = FALSE)
g <- g[g$nsites >= 2000, ]
g$chr_name <- chr$name[match(g$chr, chr$acc)]
g$mid <- (g$start + g$end) / 2
len <- chr$length[match(g$chr, chr$acc)]
g$edge <- g$start < EDGE | (len - g$end) < EDGE
g$local <- NA_real_
for (ch in unique(g$chr)) {
  i <- which(g$chr == ch); m <- g$mid[i]; f <- g$fst[i]
  for (k in seq_along(i)) {
    near <- abs(m - m[k]) <= 1e6; near[k] <- FALSE
    if (sum(near) >= 3) g$local[i[k]] <- mean(f[near])
  }
}
g$excess <- g$fst - g$local
g <- g[order(-g$excess), ]
ok <- !is.na(g$excess)
isauto  <- ok & g$chr_name != "Z"
isinner <- isauto & !g$edge
g$rank_all   <- NA; g$rank_all[ok]        <- seq_len(sum(ok))
g$rank_auto  <- NA; g$rank_auto[isauto]   <- seq_len(sum(isauto))
g$rank_inner <- NA; g$rank_inner[isinner] <- seq_len(sum(isinner))
write.csv(g, file.path(OUT, "genes_ranked.csv"), row.names = FALSE)

cols <- c("gene", "biotype", "chr_name", "start", "end", "nsites", "fst", "local",
          "excess", "edge", "rank_auto", "rank_inner")
sink(file.path(OUT, "ranking_summary.txt"), split = TRUE)
cat(sprintf("lineage: %s vs European P. major\n", LIN))
cat(sprintf("weighted FST, genome: %.3f   autosomes: %.3f\n\n", tot$fst[1], tot$fst[2]))
cat("weighted FST per chromosome (highest first):\n")
print(data.frame(chr = s$name, length_mb = round(chr$length[match(s$acc, chr$acc)] / 1e6, 1),
                 fst = round(s$fst, 3))[order(-s$fst), ], row.names = FALSE)
cat(sprintf("\nautosomal genes with >= 2000 sites and a local background: %d (%d > %g Mb from a chromosome end)\n",
            sum(isauto), sum(isinner), EDGE / 1e6))
cat(sprintf("of the top 20 autosomal genes, %d lie within %g Mb of a chromosome end\n\n",
            sum(head(g$edge[isauto], 20)), EDGE / 1e6))
cat("top 20 autosomal genes:\n")
print(head(g[isauto, cols], 20), row.names = FALSE, digits = 3)
cat(sprintf("\ntop 20 autosomal genes > %g Mb from a chromosome end:\n", EDGE / 1e6))
print(head(g[isinner, cols], 20), row.names = FALSE, digits = 3)
cat("\nMOV10L1 and its neighbours:\n")
print(g[g$gene %in% c("MOV10L1", "MLC1", "PANX2"), cols], row.names = FALSE, digits = 3)
sink()
RSCRIPT

echo
echo "Done. Results in $OUT/ (start with ranking_summary.txt)."
