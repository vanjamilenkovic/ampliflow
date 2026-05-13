# Microbiome Analysis Pipeline

A modular R Markdown pipeline for 16S rRNA and ITS amplicon sequencing data,
from raw FASTQ processing through to differential abundance analysis. Designed
to be portable and metadata-agnostic — all study-specific settings are
centralised in a single configuration block at the top of each script.

---

## Pipeline overview

| Script | Description | Input | Output |
|--------|-------------|-------|--------|
| `Fastqc_multiqc_filtered.sh` | Quality control of filtered reads | `.fastq.gz` files | FastQC + MultiQC reports |
| `01.DADA2_16S.Rmd` | DADA2 amplicon processing for 16S | Paired-end `.fastq.gz` | `ASV_table.csv`, `tax_table.csv`, `ASV_seqs.fasta` |
| `02.DADA2_ITS.Rmd` | DADA2 amplicon processing for ITS | Paired-end `.fastq.gz` | `ASV_table.csv`, `tax_table.csv`, `ASV_seqs.fasta` |
| `tree.sh` | Phylogenetic tree construction (SLURM) | `ASV_seqs.fasta` | `phylo_tree.nwk` |
| `03.phyloseq.Rmd` | Build phyloseq object (**run first**) | CSVs from DADA2, metadata CSV, tree `.nwk` | `pseq.rds` |
| `04.rarefaction.Rmd` | Rarefaction curves, Good's coverage | `pseq.rds` | Plots, depth summary |
| `05.alpha_diversity.Rmd` | Alpha diversity statistics and figures | `pseq.rds` | `results/alpha_*.csv`, `figures/alpha_diversity.png` |
| `06.ordination.Rmd` | PCoA ordination (Bray-Curtis, UniFrac) | `pseq.rds` | `graphs/ordination_*.png` |
| `07.permanova.Rmd` | PERMANOVA, betadisper, pairwise tests | `pseq.rds` | `results/permanova_*.csv` |
| `08.composition.Rmd` | Taxonomic composition bar plots | `pseq.rds` | `graphs/composition_*.png` |
| `09.DESeq2.Rmd` | Differential abundance, volcano plots, heatmaps | `pseq.rds` | `results/deseq2_*.csv`, `graphs/volcano_*.png`, `graphs/heatmap_*.png` |

---

## Prerequisites

### R packages

Install from CRAN:

```r
install.packages(c(
  "dplyr", "tidyr", "purrr", "tibble", "readr", "stringr", "forcats",
  "ggplot2", "ggrepel", "patchwork", "ggpubr",
  "vegan", "lme4", "lmerTest", "emmeans", "rstatix", "car",
  "matrixStats", "data.table", "here"
))
```

Install from Bioconductor:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "phyloseq", "DADA2", "DESeq2",
  "microbiome", "microViz", "microbiomeutilities",
  "picante", "ComplexHeatmap", "circlize"
))
```

Install from GitHub:

```r
# pairwiseAdonis — pairwise PERMANOVA with multiple-testing correction
install.packages("remotes")
remotes::install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")
```

### HPC modules (SLURM scripts)

- MAFFT ≥ 7.4 (sequence alignment)
- FastTree ≥ 2.1 (phylogenetic tree)
- FastQC ≥ 0.11.9 (read quality)
- MultiQC ≥ 1.9 (quality report aggregation)

---

## Input file formats

### DADA2 scripts (`01` and `02`)

Paired-end `.fastq.gz` files in a single directory, following the Illumina naming
convention: `SampleID_R1_001.fastq.gz` / `SampleID_R2_001.fastq.gz`.

### `03.phyloseq.Rmd` — the central assembly script

| File | Format | Notes |
|------|--------|-------|
| ASV table | CSV, rows = ASVs, columns = samples | Header row; row names in first column |
| Taxonomy table | CSV, rows = ASVs, columns = ranks (`Kingdom`…`Species`) | Row names must match ASV table |
| Metadata | CSV, rows = samples | Must contain a sample-ID column matching ASV table column names |
| Phylogenetic tree | Newick `.nwk` | Optional; required for UniFrac distances and Faith's PD |

---

## How to run

1. Edit the **USER CONFIGURATION** block at the top of `03.phyloseq.Rmd` to
   point to your input files and define your metadata column names, factor
   levels, and group labels.

2. Knit `03.phyloseq.Rmd`. This saves `pseq.rds` to the project root.

3. Knit the analysis scripts (`04`–`09`) in any order. Each begins with
   `pseq <- readRDS(here("pseq.rds"))` and defines its own configuration
   block for script-specific settings (e.g. number of permutations, taxonomic
   levels to plot, DESeq2 contrasts).

4. For SLURM scripts (`tree.sh`, `Fastqc_multiqc_filtered.sh`): edit the
   **USER CONFIGURATION** section at the top, then submit with `sbatch`.

> **Tip:** Use the `here` package to keep paths relative to the project root.
> Open the project as an RStudio Project (`.Rproj`) or set the working
> directory to the folder containing `pseq.rds` before knitting.

---

## Configuration guide

Each script has a `## ── USER CONFIGURATION ──` block. The variables you are
most likely to need to change are:

| Variable | Where set | Purpose |
|----------|-----------|---------|
| `file_pseq_rds` | Every script | Path to `pseq.rds` (default: `here("pseq.rds")`) |
| `col_sample_id` | `03` | Column in your metadata CSV whose values become sample names |
| `col_color` / `col_group` | `03`, `05`–`09` | Metadata column used as the primary grouping variable (e.g. `"Group"`, `"Treatment"`) |
| `col_shape` / `col_timepoint` | `03`, `05`–`09` | Timepoint or secondary grouping column (e.g. `"Timepoint"`, `"Week"`) |
| `col_location` | `03`, `05`–`09` | Spatial grouping column (e.g. `"Site"`, `"Compartment"`) — used for per-location faceting |
| `col_block` | `03`, `05`, `07` | Blocking / random-effects variable for repeated-measures models (e.g. `"Individual"`, `"PlantID"`) |
| `group_levels` | `03`, `05`–`08` | Unique values of `col_color` in the order you want them displayed |
| `group_palette` | `03`, `05`–`06` | One hex colour per group, same order as `group_levels` |
| `group_recode` | `03`, `05`–`09` | Named vector mapping raw metadata values to display labels — set to `c()` if not needed |
| `deseq_reference` | `09` | Reference group (denominator) for DESeq2 fold-change calculation |
| `deseq_contrasts` | `09` | Groups to compare against `deseq_reference` |
| `formula_full` / `formula_best` | `03`, `07` | PERMANOVA formulas using your own column names — update `formula_best` after inspecting `formula_full` output |
| `rarefaction_depth` | `04` | Rarefaction depth — set after inspecting the rarefaction curves |
| `n_perm` | `07` | Number of PERMANOVA permutations (999 for exploration, 9999 for publication) |

---

## Output structure

```
project/
├── pseq.rds                    # phyloseq object (central data file)
├── results/
│   ├── alpha_normality.csv
│   ├── alpha_omnibus_kruskal.csv
│   ├── alpha_pairwise_dunn.csv
│   ├── alpha_mixed_anova_typeIII.csv
│   ├── permanova_full_model.csv
│   ├── permanova_best_model.csv
│   ├── permanova_per_location.csv
│   ├── betadisper_results.csv
│   ├── pairwise_permanova.csv
│   ├── deseq2_results_full.csv
│   ├── deseq2_results_by_timepoint.csv
│   └── deseq2_significant_by_timepoint.csv
├── figures/
│   └── alpha_diversity.png
└── graphs/
    ├── ordination_all_locations.png
    ├── ordination_per_location.png
    ├── composition_phylum_family.png
    ├── volcano_plots.png
    ├── heatmap_top_ASVs.png
    └── heatmap_top_ASVs_by_timepoint.png
```

---

## Citation

If you use these scripts, please cite the key packages:

- **DADA2:** Callahan et al. (2016) *Nature Methods* 13, 581–583
- **phyloseq:** McMurdie & Holmes (2013) *PLOS ONE* 8(4): e61217
- **vegan:** Oksanen et al. (2024) <https://CRAN.R-project.org/package=vegan>
- **DESeq2:** Love et al. (2014) *Genome Biology* 15, 550
- **microViz:** Barnett et al. (2021) *Journal of Open Source Software* 6(63), 3201
