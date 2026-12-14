#!/usr/bin/env bash
#
# Principal component analysis of 28 male individuals on the five
# largest autosomes, using alignments retrieved from IPARUS.
#
#   8 P. minor, eastern Himalayas   (groups follow Qu et al. 2015)
#   8 P. minor, Central/East China
#   8 P. major, Europe
#   4 P. major, Asia
#
# Each chromosome is run as a separate ANGSD job in parallel; the
# genotype likelihoods are then joined and passed to PCAngsd.
#
# Output, in the directory named by OUT
#   all28_pca.cov     covariance matrix
#   all28.bamlist     sample order, needed when plotting
#   all28.beagle.gz   genotype likelihoods of the SNPs used
#
# Requires: ANGSD >= 0.941, PCAngsd, samtools

set -euo pipefail

THREADS_PER_CHR=3      # 5 chromosomes x 3 threads = 15 threads in total
PCA_THREADS=16
WORKING_DIR="/vol/storage/iparus"
REF="GCF_001522545.3_Parus_major1.1_genomic.fna"
OUT="pca_5chr_28"

# Five largest autosomes in Parus_major1.1
CHROMS=(
  "NC_031769.1"   # chromosome 2    150.3 Mb
  "NC_031768.1"   # chromosome 1    114.1 Mb
  "NC_031770.1"   # chromosome 3    111.6 Mb
  "NC_031773.1"   # chromosome 1A    71.4 Mb
  "NC_031771.1"   # chromosome 4     68.0 Mb
)

# Require data in at least this many of the 28 individuals (75%)
MININD=21

cd "$WORKING_DIR"
mkdir -p "$OUT"

for prog in angsd pcangsd samtools; do
    command -v "$prog" >/dev/null 2>&1 || { echo "ERROR: $prog not in PATH"; exit 1; }
done

# ------------------------------------------------------------
# Samples
#
# Order matters: the plotting script matches each row of the
# covariance matrix to this list.
# ------------------------------------------------------------

cat > "$OUT/all28.bamlist" <<'EOF'
bams/SRR1793405_sorted_dedup.bam
bams/SRR1793406_sorted_dedup.bam
bams/SRR1793407_sorted_dedup.bam
bams/SRR1793417_sorted_dedup.bam
bams/SRR1793420_sorted_dedup.bam
bams/SRR1793422_sorted_dedup.bam
bams/SRR1793424_sorted_dedup.bam
bams/SRR9656369_sorted_dedup.bam
bams/SRR1793437_sorted_dedup.bam
bams/SRR1793438_sorted_dedup.bam
bams/SRR1793439_sorted_dedup.bam
bams/SRR1793442_sorted_dedup.bam
bams/SRR1793445_sorted_dedup.bam
bams/SRR9656355_sorted_dedup.bam
bams/SRR9656357_sorted_dedup.bam
bams/SRR9656367_sorted_dedup.bam
bams/SRR2961674_sorted_dedup.bam
bams/SRR2961676_sorted_dedup.bam
bams/SRR2961680_sorted_dedup.bam
bams/SRR2961689_sorted_dedup.bam
bams/SRR2961699_sorted_dedup.bam
bams/SRR2961701_sorted_dedup.bam
bams/SRR2961712_sorted_dedup.bam
bams/SRR2961728_sorted_dedup.bam
bams/SRR1793428_sorted_dedup.bam
bams/SRR1793430_sorted_dedup.bam
bams/SRR1793432_sorted_dedup.bam
bams/SRR1793435_sorted_dedup.bam
EOF

# every BAM must exist and be indexed
while read -r bam; do
    [[ -f "$bam" ]] || { echo "ERROR: $bam not found"; exit 1; }
    [[ -f "$bam.bai" || -f "${bam%.bam}.bai" ]] || samtools index "$bam"
done < "$OUT/all28.bamlist"

[[ -f "${REF}.fai" ]] || samtools faidx "$REF"
echo "analysing: ${CHROMS[*]}"

# ------------------------------------------------------------
# Genotype likelihoods, one ANGSD job per chromosome in parallel
#
# A joint run over all individuals, so major and minor alleles are
# assigned consistently across samples. Same filters as before.
# ------------------------------------------------------------

for c in "${CHROMS[@]}"; do
    angsd \
        -bam "$OUT/all28.bamlist" \
        -ref "$REF" \
        -r "$c" \
        -out "$OUT/part_$c" \
        -nThreads "$THREADS_PER_CHR" \
        -GL 2 -doGlf 2 -doMajorMinor 1 -doMaf 1 -doCounts 1 \
        -SNP_pval 1e-6 -minMaf 0.05 \
        -minMapQ 30 -minQ 20 -minInd "$MININD" \
        -remove_bads 1 -uniqueOnly 1 -only_proper_pairs 1 \
        -skipTriallelic 1 \
        > "$OUT/part_$c.log" 2>&1 &
done
wait

# stop if any chromosome failed or produced no output
for c in "${CHROMS[@]}"; do
    [[ -s "$OUT/part_$c.beagle.gz" ]] || { echo "ERROR: no output for $c, see $OUT/part_$c.log"; exit 1; }
done

# join the parts: header from the first file, then all data lines
first=1
for c in "${CHROMS[@]}"; do
    if [[ $first -eq 1 ]]; then zcat "$OUT/part_$c.beagle.gz"; first=0
    else zcat "$OUT/part_$c.beagle.gz" | tail -n +2; fi
done | gzip > "$OUT/all28.beagle.gz"

NSNP=$(( $(zcat "$OUT/all28.beagle.gz" | wc -l) - 1 ))
echo "SNPs: $NSNP"
for c in "${CHROMS[@]}"; do
    echo "  $c: $(( $(zcat "$OUT/part_$c.beagle.gz" | wc -l) - 1 ))"
done

# ------------------------------------------------------------
# Covariance matrix
# ------------------------------------------------------------

pcangsd -b "$OUT/all28.beagle.gz" -o "$OUT/all28_pca" -t "$PCA_THREADS"

echo
echo "Done. Covariance matrix: $OUT/all28_pca.cov"
echo "Sample order:           $OUT/all28.bamlist"
