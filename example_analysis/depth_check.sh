#!/usr/bin/env bash
#
# Read depth and mapping quality across the MOV10L1 signal, per
# individual, to check that it is not caused by a copy-number difference
# or by mismapped reads (Supplementary Information, "Read Depth and
# Mapping Checks").
#
# Uses the sample lists written by fst_lineage.sh, so run that first:
#   bash fst_lineage.sh eh
#   bash fst_lineage.sh ce
#   bash depth_check.sh
#
# Output, in the directory named by OUT
#   depth.tsv    per individual: mean depth in the control interval and in
#                the elevated interval, and their ratio
#   mapq.tsv     per individual: reads over the gene, reads with MAPQ >= 30,
#                and their proportion
#   summary.txt  range and mean of both per group
#
# Requires: samtools, R

set -euo pipefail

WORKING_DIR="/vol/storage/iparus"
OUT="depth_check"

# Elevated interval (European-branch PBS > 2), a control interval 80 kb
# away, and the gene itself (RefSeq coordinates, chromosome 1A)
REGION="NC_031773.1:18511000-18528000"
CONTROL="NC_031773.1:18400000-18432000"
GENE="NC_031773.1:18495648-18527507"    # MOV10L1

cd "$WORKING_DIR"
mkdir -p "$OUT"

for prog in samtools Rscript; do
    command -v "$prog" >/dev/null 2>&1 || { echo "ERROR: $prog not in PATH"; exit 1; }
done

declare -A LIST=( [eh]=fst_eh/minor.bamlist [ce]=fst_ce/minor.bamlist [eu]=fst_eh/major.bamlist )
for grp in eh ce eu; do
    [[ -s "${LIST[$grp]}" ]] || { echo "ERROR: ${LIST[$grp]} missing; run fst_lineage.sh eh and ce first"; exit 1; }
done

# mean depth over an interval, every position counted (also zero depth),
# bases with quality >= 20 in reads with mapping quality >= 30
meandepth() {
    samtools depth -a -q 20 -Q 30 -r "$1" "$2" \
      | awk '{t+=$3} END {if (NR>0) printf "%.2f", t/NR; else printf "NA"}'
}

printf 'group\tsample\tcontrol\tregion\tratio\n' > "$OUT/depth.tsv"
printf 'group\tsample\treads\treads_q30\tprop_q30\n' > "$OUT/mapq.tsv"

for grp in eh ce eu; do
    while read -r bam; do
        [[ -n "$bam" ]] || continue
        s=$(basename "$bam" _sorted_dedup.bam)

        c=$(meandepth "$CONTROL" "$bam")
        r=$(meandepth "$REGION"  "$bam")
        printf '%s\t%s\t%s\t%s\t%.3f\n' "$grp" "$s" "$c" "$r" \
               "$(echo "$r / $c" | bc -l)" >> "$OUT/depth.tsv"

        # primary alignments only (no secondary 0x100, supplementary 0x800
        # or unmapped 0x4 reads)
        t=$(samtools view -c -F 0x904       "$bam" "$GENE")
        q=$(samtools view -c -F 0x904 -q 30 "$bam" "$GENE")
        printf '%s\t%s\t%s\t%s\t%.3f\n' "$grp" "$s" "$t" "$q" \
               "$(echo "$q / $t" | bc -l)" >> "$OUT/mapq.tsv"
    done < "${LIST[$grp]}"
done

Rscript - "$OUT" <<'RSCRIPT' | tee "$OUT/summary.txt"
OUT <- commandArgs(trailingOnly = TRUE)[1]
d <- read.delim(file.path(OUT, "depth.tsv"))
m <- read.delim(file.path(OUT, "mapq.tsv"))
lab <- c(eh = "eastern Himalayas", ce = "Central/East China", eu = "Europe")
cat("depth ratio (elevated interval / control) and proportion of reads with MAPQ >= 30\n\n")
for (g in names(lab)) {
  r <- d$ratio[d$group == g]; p <- m$prop_q30[m$group == g]
  cat(sprintf("%-20s n=%d  depth ratio %.2f-%.2f (mean %.2f)  MAPQ>=30 %.1f-%.1f%%\n",
              lab[[g]], length(r), min(r), max(r), mean(r), 100 * min(p), 100 * max(p)))
}
RSCRIPT

echo
echo "Done. Results in $OUT/."
