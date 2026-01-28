# RNA-Seq Shiny Apps (Differential Expression + Power Analysis)

This repository contains a set of **R/Shiny applications** created for an RNA-seq / bioinformatics workflow. The apps focus on:

- Running **DESeq2 differential expression** from a count matrix
- Visual QC/diagnostics (library size bar plot, dispersion plot, dendrogram, heatmap, PCA)
- **Power analysis** to estimate required sample size
- Optional merging of DE results with a provided annotation table

## What’s in this repo

- `apps/`
  - `01_false_positives_simulation/`: simulate false positives and visualize the p-value distribution
  - `02_power_analysis_demo/`: basic distribution + t-test + power analysis Shiny demo
  - `03_deseq2_basic/`: DESeq2 differential expression + core QC plots
  - `04_deseq2_annotation_merge/`: DESeq2 + volcano + merge with annotation + downloads
- `data/`
  - `rna_seq_example/`: canonical example dataset for the DESeq2 apps
- `archive/`
  - previous/alternate versions kept for reference

## Quickstart

### 1) Install R dependencies

You’ll need R plus the packages used by the apps.

In R:

```r
install.packages(c(
  "shiny",
  "ggplot2",
  "pheatmap",
  "RColorBrewer",
  "pwr",
  "dplyr"
))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install("DESeq2")
```

### 2) Run an app

From R / RStudio:

```r
shiny::runApp("apps/01_false_positives_simulation")
# or
shiny::runApp("apps/02_power_analysis_demo")
# or
shiny::runApp("apps/03_deseq2_basic")
# or
shiny::runApp("apps/04_deseq2_annotation_merge")
```

## Input files (for the DE apps)

### Count table (CSV)

The DE apps expect a CSV count table where:

- The **first column is `Geneid`**
- Remaining columns are sample counts
- Sample columns are detected by name patterns:
  - Control samples contain `Cont` in the column name
  - Treatment samples contain `Heat` in the column name

Example count tables are included in:

- `data/rna_seq_example/counts.csv`

### Annotation table 

Some apps let you upload an annotation table and merge it with DE results.

- `apps/04_deseq2_annotation_merge/` expects a **CSV** annotation table that **must contain a `Geneid` column** for merging.
- A sample annotation CSV is included at `data/rna_seq_example/annotation.csv`.
- A BED annotation file is included at `data/rna_seq_example/annotation.bed`.

## What you get

Depending on which app you run, you can generate:

- Count preview table
- Library size bar plot
- Dispersion plot
- P-value histogram (some versions)
- Cluster dendrogram
- Sample distance heatmap
- PCA plot
- Power analysis summary
- Volcano plot (some versions)
- Downloadable DE gene tables (some versions)

## Notes / tips

- If you run into package installation issues on macOS (especially Bioconductor packages), make sure you have a working compiler toolchain (Xcode Command Line Tools) and use a recent R version.
- If you want to see previous iterations of the apps/datasets, check `archive/`.

## License

If you plan to share this publicly, add a license file (e.g., MIT) and update this section.
