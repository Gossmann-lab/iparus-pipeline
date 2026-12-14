# Example analysis: *Parus minor* vs. European *Parus major*

[← back to the main README](../README.md)

These scripts reproduce the example analysis of the IPARUS manuscript (section "Example Analysis" and the Supplementary Information) from BAM files of **Database Version 1.0**. They compare two groups of *Parus minor* from China with European *Parus major* across the genome:

- **Population structure (PCA)** of 28 individuals on the five largest autosomes.
- **Genetic divergence (FST)** of each *P. minor* group against European *P. major*, in windows and per gene.
- **Three-group FST and the population branch statistic (PBS)**, which shows on which branch (European *P. major*, eastern Himalayan or Central/East China *P. minor*) the differentiation lies.
- **Read depth and mapping quality** at the candidate gene *MOV10L1*, to rule out copy-number or mapping artefacts.

All analyses use genotype likelihoods (ANGSD) instead of called genotypes, so samples with low coverage (3.9–16×) can be used directly.

## Samples

28 males. The *P. minor* groups follow Qu et al. (2015).

| group | n | used in | accessions |
|---|---|---|---|
| *P. minor*, eastern Himalayas (EH) | 8 | PCA, FST, PBS | SRR1793405, SRR1793406, SRR1793407, SRR1793417, SRR1793420, SRR1793422, SRR1793424, SRR9656369 |
| *P. minor*, Central/East China (CE) | 8 | PCA, FST, PBS | SRR1793437, SRR1793438, SRR1793439, SRR1793442, SRR1793445, SRR9656355, SRR9656357, SRR9656367 |
| *P. major*, Europe (EU) | 8 | PCA, FST, PBS | SRR2961674, SRR2961676, SRR2961680, SRR2961689, SRR2961699, SRR2961701, SRR2961712, SRR2961728 |
| *P. major*, Asia | 4 | PCA only | SRR1793428, SRR1793430, SRR1793432, SRR1793435 |

The sample lists are written inside the scripts. If you use your own samples, the [sex check](../README.md#step-2-sex-check) tells you which are male and which are female.

## Tools

You need samtools and R (see [Installation](../README.md#installation) in the main README), plus:

| tool | version | used for |
|---|---|---|
| ANGSD (with `realSFS`) | 0.941 or newer | site allele frequencies, 2D-SFS, FST, PBS, genotype likelihoods |
| PCAngsd | any recent | covariance matrix for the PCA |
| bc | any | small calculations in the scripts (usually already installed) |

The R scripts use base R only, no extra packages. Install ANGSD and PCAngsd like this:

```bash
cd ~/tools

# ANGSD (realSFS is built with it)
git clone --recursive https://github.com/samtools/htslib.git
git clone https://github.com/ANGSD/angsd.git
cd htslib && make && cd ../angsd && make HTSSRC=../htslib && cd ..

# PCAngsd (needs Python 3 and pip)
git clone https://github.com/Rosemeis/pcangsd.git
cd pcangsd && pip3 install . && cd ..
```

Then add ANGSD to your PATH by adding this line to the end of `~/.bashrc`:

```bash
export PATH=~/tools/angsd:~/tools/angsd/misc:$PATH
```

## Input

Put everything in one working folder (`WORKING_DIR` at the top of each shell script, `/vol/storage/iparus` as written):

```
iparus/
├── GCF_001522545.3_Parus_major1.1_genomic.fna   ← reference
├── GCF_001522545.3_Parus_major1.1_genomic.gff   ← RefSeq annotation (same FTP folder as the reference)
└── bams/
    ├── SRR1793405_sorted_dedup.bam   (+ .bai)
    └── ...                           ← the 28 BAMs from the IPARUS database
```

After downloading the BAMs, check that they arrived intact (see [Checking downloaded BAM files](../README.md#checking-downloaded-bam-files)).

The annotation is in the same NCBI folder as the reference:

```bash
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/522/545/GCF_001522545.3_Parus_major1.1/GCF_001522545.3_Parus_major1.1_genomic.gff.gz
gunzip GCF_001522545.3_Parus_major1.1_genomic.gff.gz
```

## Running

Run the steps in this order. The shell scripts change into `WORKING_DIR` themselves; the R scripts must be run **from the working folder**, as they read and write folders relative to it. In the commands below, `$REPO` is the folder of this repository.

| step | command | needs | output folder |
|---|---|---|---|
| 1 | `bash $REPO/example_analysis/pca_5chr.sh` | BAMs, reference | `pca_5chr_28/` |
| 2 | `Rscript $REPO/example_analysis/plot_pca_5chr.R` | step 1 | `pca_5chr_28/` |
| 3 | `bash $REPO/example_analysis/fst_lineage.sh eh` | BAMs, reference, annotation | `fst_eh/` |
| 4 | `bash $REPO/example_analysis/fst_lineage.sh ce` | BAMs, reference, annotation (reuses the European SAFs of step 3) | `fst_ce/` |
| 5 | `bash $REPO/example_analysis/fst_pbs.sh` | steps 3 and 4, annotation | `fst_pbs/` |
| 6 | `bash $REPO/example_analysis/depth_check.sh` | steps 3 and 4 (sample lists), BAMs | `depth_check/` |
| 7 | `Rscript $REPO/example_analysis/plot_fst_genome.R fst_eh` (and `fst_ce`, `fst_pbs/pbs_eu`) | steps 3–5 | `fst_eh/`, `fst_ce/`, `fst_pbs/pbs_eu/` |
| 8 | `Rscript $REPO/example_analysis/plot_gene_zoom.R` | step 5 | `fst_pbs/pbs_eu/` |

Thread settings are at the top of each shell script (`MAX_JOBS`, `THREADS_PER_JOB`, `SFS_THREADS`, `THREADS_PER_CHR`, `PCA_THREADS`). Each script skips steps whose output already exists, so an interrupted run can be restarted with the same command.

## What the scripts do

### `pca_5chr.sh`

1. **Genotype likelihoods** for all 28 individuals in one joint ANGSD run per chromosome (chromosomes 1, 1A, 2, 3 and 4, run in parallel), so that major and minor alleles are assigned the same way in every sample. Only SNPs are kept: p < 1e-6, minor allele frequency ≥ 0.05, data in at least 21 of the 28 individuals. Reads: mapping quality ≥ 30, uniquely mapped, proper pairs; bases: quality ≥ 20.
2. **Covariance matrix** with PCAngsd.

`plot_pca_5chr.R` computes the principal components from the matrix and plots PC1 vs PC2 and PC1 vs PC3, one file each.

### `fst_lineage.sh eh|ce`

1. **Site allele frequency likelihoods** for the chosen *P. minor* group and the European *P. major*, per chromosome (`angsd -doSaf`). Same read and base filters as above; data in at least 6 of the 8 individuals; triallelic sites excluded.
2. **Joint site frequency spectrum** of the two groups per chromosome (`realSFS`), summed into a genome-wide spectrum that is used as the prior for FST.
3. **FST** (`realSFS fst`, Reynolds' estimator): weighted FST (ratio of averages) per chromosome and genome-wide; in 50 kb windows (10 kb step) and 5 kb windows (1 kb step).
4. **FST per gene**: sum(α)/sum(β) over all sites inside each annotated gene (RefSeq GFF), the same estimator as the genome-wide value.
5. **Ranking genes against their background.** Each gene is compared with the mean FST of the other genes within 1 Mb (at least three needed) and genes are ranked by this excess. Only genes with at least 2,000 sites are kept. Genes within 1 Mb of a chromosome end are ranked separately (`rank_inner` is the rank among the others), because their background has genes on one side only and chromosome ends are prone to assembly and mapping problems. The Z chromosome is reported but left out of the ranking.

### `fst_pbs.sh`

1. **EH vs CE joint site frequency spectrum**, from the SAF files of `fst_lineage.sh`; the EH–EU and CE–EU spectra are taken from `fst_eh/` and `fst_ce/`.
2. **Three-group FST index** per chromosome, on the sites covered in all three groups, giving the three pairwise FSTs and the PBS of each group in 50 kb and 5 kb windows.
3. **Per gene and per chromosome**: the three FSTs from summed per-site values, and PBS from them with the formula ANGSD uses for windows: PBS_A = (T_AB + T_AC − T_BC) / 2, with T = −log(1 − FST) (Yi et al. 2010).
4. **Ranking** of genes by European-branch PBS and by EH–CE FST, against the local background as above.

With a single *P. major* group, PBS for the European branch includes both differentiation between the species and differentiation specific to the sampled European birds.

### `depth_check.sh`

For every individual of the three FST groups: mean read depth over the elevated interval at *MOV10L1* (chromosome 1A, 18,511,000–18,528,000) relative to a control interval 80 kb away (18,400,000–18,432,000), and the share of primary reads over the gene with mapping quality ≥ 30. Similar values in all groups argue against copy-number or mapping differences as the cause of the signal.

### `plot_fst_genome.R` and `plot_gene_zoom.R`

`plot_fst_genome.R <folder>` plots the 50 kb windows across the genome for one folder (`fst_eh`, `fst_ce`, `fst_pbs/pbs_eu` or `fst_pbs/ehce`). As set up, only *MOV10L1* is marked, as in the manuscript (`FOCAL`, `ONLY_FOCAL` at the top). It also draws the best gene of each chromosome away from the chromosome ends, over the whole chromosome and in a ±300 kb zoom, and lists these candidates and the top genes at chromosome ends in tables.

`plot_gene_zoom.R [folder] [gene]` plots one gene in 5 kb windows. Without arguments it draws *MOV10L1* for European-branch PBS, with the windows of PBS > 2 shaded, as in the manuscript.

## Output

`pca_5chr_28/`:

| file | contents |
|---|---|
| `all28_pca.cov` | covariance matrix (28 × 28) |
| `all28.bamlist` | sample order; row *i* of the matrix is line *i* of this file |
| `all28.beagle.gz` | genotype likelihoods of the SNPs used |
| `pca_28_pc1_pc2.pdf`, `pca_28_pc1_pc3.pdf` | PCA plots |
| `pca_28_5chr_scores.tsv` | PC scores per individual |

`fst_eh/` and `fst_ce/`:

| file | contents |
|---|---|
| `chromosomes.tsv` | accession, name and length of each chromosome analysed |
| `genome.2dsfs` | genome-wide joint site frequency spectrum |
| `chr_fst.tsv` | weighted FST per chromosome, autosomes and genome |
| `windows_50kb.txt`, `windows_5kb.txt` | windowed FST (region, chromosome, midpoint, number of sites, FST) |
| `fst_per_gene.txt` | FST per annotated gene, with number of sites |
| `genes_ranked.csv` | genes with FST, local background, excess and ranks |
| `ranking_summary.txt` | overview: FST per chromosome, top genes, *MOV10L1* |
| `fst_genome_wide.pdf`, `fst_candidates.pdf`, `fst_candidates.tsv`, `fst_edge_genes.tsv` | from `plot_fst_genome.R` |

`fst_pbs/`:

| file | contents |
|---|---|
| `ehce.2dsfs` | genome-wide EH vs CE joint site frequency spectrum |
| `windows_50kb.txt`, `windows_5kb.txt` | windows with the three FSTs (`Fst01` EH–CE, `Fst02` EH–EU, `Fst12` CE–EU) and PBS of each group (`PBS0` EH, `PBS1` CE, `PBS2` EU) |
| `chr_stats.tsv` | the three FSTs and three PBS values per chromosome, autosomes and genome |
| `genes_all.csv` | the same per gene, with local background, excess and ranks for European-branch PBS and EH–CE FST |
| `summary.txt` | overview, top genes and the genes discussed in the manuscript |
| `pbs_eu/`, `ehce/` | European-branch PBS and EH–CE FST in the layout of `fst_eh/`, for the plotting scripts; `pbs_eu/zoom_MOV10L1.pdf` and `.png` from `plot_gene_zoom.R` |

`depth_check/`:

| file | contents |
|---|---|
| `depth.tsv` | per individual: mean depth in the control and the elevated interval, and their ratio |
| `mapq.tsv` | per individual: primary reads over *MOV10L1*, those with MAPQ ≥ 30, and their proportion |
| `summary.txt` | range and mean per group |
