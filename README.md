# Differential Expression Analysis and Functional Enrichment Pipeline

A comprehensive R pipeline for RNA-seq data analysis including differential expression analysis, gene ontology enrichment, pathway analysis, GSEA, and network analysis.

## Table of Contents

- [Overview](#overview)
- [Features](#features)
- [Requirements](#requirements)
- [Installation](#installation)
- [Usage](#usage)
- [Input Files](#input-files)
- [Output Structure](#output-structure)
- [Configuration](#configuration)
- [Pipeline Steps](#pipeline-steps)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)
- [License](#license)

## Overview

This pipeline automates the complete workflow for RNA-seq differential expression analysis and functional enrichment. It takes raw count matrices and sample metadata as input, performs statistical analysis using DESeq2, and generates comprehensive functional annotations using multiple databases and methods.

## Features

- **Differential Expression Analysis**
  - DESeq2-based statistical analysis
  - Volcano plot visualization
  - Automatic separation of upregulated and downregulated genes

- **Gene Ontology (GO) Enrichment**
  - Biological Process (BP) ontology
  - Separate analysis for up/down-regulated genes
  - Dotplot visualizations

- **Pathway Enrichment**
  - KEGG pathway analysis via pathfindR
  - Reactome pathway enrichment
  - Multiple pathway visualization options

- **Gene Set Enrichment Analysis (GSEA)**
  - Standard GSEA with GO terms
  - MSigDB collection analysis (H, C1-C8)
  - Ranked gene list approach

- **Network Analysis**
  - HumanNet-based protein interaction networks
  - Network statistics and visualization
  - Subnetwork analysis of highly connected genes

- **Automated Reporting**
  - Summary statistics for each analysis
  - Organized output folders
  - CSV exports for all results

## Requirements

### R Version
- R >= 4.0.0

### Bioconductor Packages
```r
BiocManager::install(c(
  "DESeq2",
  "org.Hs.eg.db",
  "AnnotationDbi",
  "clusterProfiler",
  "DOSE",
  "pathview",
  "EnsDb.Hsapiens.v86",
  "GOfuncR",
  "ReactomePA"
))
```

### CRAN Packages
```r
install.packages(c(
  "tidyverse",
  "tidyr",
  "ggplot2",
  "pathfindR",
  "igraph",
  "msigdbr"
))
```

## Installation

1. Clone this repository:
```bash
git clone https://github.com/yourusername/DEA_Functional_Enrichment.git
cd DEA_Functional_Enrichment
```

2. Install required R packages (see [Requirements](#requirements))

3. (Optional) Download HumanNet database for network analysis:
   - Download HumanNet-XC.tsv from [HumanNet](https://www.inetbio.org/humannet/)
   - Update the `humannet_path` variable in the script (line 793)

## Usage

### Command Line

```bash
Rscript DEA_and_Enrichment.R comparisons.csv
```

### RStudio

```r
source("DEA_and_Enrichment.R")
```

## Input Files

### 1. Comparison File (CSV)

A CSV file with three columns specifying the analyses to run:

| Column | Description |
|--------|-------------|
| raw_count_file | Path to raw count matrix (genes × samples) |
| condition_file | Path to sample metadata file |
| output_path | Directory where results will be saved |

**Example:**
```csv
/path/to/counts_RAW.csv,/path/to/conditions.csv,/path/to/output
/path/to/experiment2_RAW.csv,/path/to/conditions2.csv,/path/to/output2
```

### 2. Raw Count Matrix (CSV)

Gene expression counts with genes as rows and samples as columns.

**Format:**
```csv
gene_id,sample1,sample2,sample3,sample4
ENSG00000000003.15,1234,5678,2345,6789
ENSG00000000005.6,432,876,543,987
...
```

**Requirements:**
- Gene IDs should be ENSEMBL format (version numbers will be automatically removed)
- First column: gene IDs
- Remaining columns: sample counts
- No missing values

### 3. Condition File (CSV)

Sample metadata specifying treatment groups.

**Format:**
```csv
samples,condition
sample1,Control
sample2,Control
sample3,Treatment
sample4,Treatment
```

**Requirements:**
- First column: "samples" (must match count matrix column names)
- Second column: "condition"
- Must include "Control" group (used as reference)

## Output Structure

The pipeline creates organized folders for each analysis:

```
output_path/
├── <analysis_name>_deseq/
│   ├── <analysis_name>_p-value-005_log1.csv
│   ├── <analysis_name>_not_cutoff.csv
│   ├── <analysis_name>_upregulated_genes.csv
│   ├── <analysis_name>_downregulated_genes.csv
│   └── <analysis_name>_volcano_plot.pdf
│
├── <analysis_name>_go_results/
│   ├── <analysis_name>_GO_upregulated.csv
│   ├── <analysis_name>_GO_downregulated.csv
│   ├── <analysis_name>_GO_all.csv
│   ├── <analysis_name>_GO_upregulated_plot.png
│   └── <analysis_name>_GO_downregulated_plot.png
│
├── <analysis_name>_pathway_enrichment/
│   ├── <analysis_name>_pathway_upregulated.csv
│   ├── <analysis_name>_pathway_downregulated.csv
│   ├── <analysis_name>_pathway_upregulated_plot.png
│   └── <analysis_name>_pathway_downregulated_plot.png
│
├── <analysis_name>_reactome_pathway_enrichment/
│   ├── <analysis_name>_reactome_upregulated.csv
│   ├── <analysis_name>_reactome_downregulated.csv
│   ├── <analysis_name>_reactome_upregulated_plot.png
│   └── <analysis_name>_reactome_downregulated_plot.png
│
├── <analysis_name>_gsea_enrichment/
│   ├── <analysis_name>_gsea.csv
│   └── <analysis_name>_gsea_plot.png
│
├── <analysis_name>_GSEA-MSigDB_enrichment/
│   ├── collection_H.csv
│   ├── collection_C1.csv
│   ├── ... (C2-C8)
│   └── collection_*.png
│
├── <analysis_name>_network_interaction/
│   ├── <analysis_name>_network_data.csv
│   ├── <analysis_name>_network_plots.pdf
│   ├── node_degrees.csv
│   └── network_statistics.txt
│
└── <analysis_name>_summary.csv
```

## Configuration

Key parameters can be adjusted at the top of the script (Section 3):

```r
# Statistical thresholds
PVALUE_CUTOFF <- 0.05      # Adjusted p-value cutoff
LOG2FC_CUTOFF <- 1         # Log2 fold change threshold

# Visualization parameters
PLOT_WIDTH <- 400
PLOT_HEIGHT <- 700
PLOT_FONT_SIZE <- 14

# GSEA parameters
GSEA_MIN_SIZE <- 100       # Minimum gene set size
GSEA_MAX_SIZE <- 500       # Maximum gene set size

# Pathway parameters
PATHWAY_MIN_SIZE <- 10
PATHWAY_MAX_SIZE <- 500

# MSigDB collections to analyze
MSIGDB_COLLECTIONS <- c('H', 'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8')
```

## Pipeline Steps

### 1. Data Loading and Preparation
- Reads raw count matrix and sample conditions
- Validates input data
- Matches samples between count matrix and conditions

### 2. Differential Expression Analysis (DESeq2)
- Normalizes count data
- Estimates size factors and dispersions
- Performs statistical testing
- Filters results by p-value and fold change thresholds

### 3. Gene Annotation
- Maps ENSEMBL IDs to gene symbols
- Retrieves ENTREZ IDs and gene names
- Removes duplicates and NA values

### 4. Gene Ontology Enrichment
- Enriches for Biological Process terms
- Analyzes upregulated and downregulated genes separately
- Generates visualization plots

### 5. Pathway Enrichment
- **KEGG pathways**: Uses pathfindR for active subnetwork search
- **Reactome pathways**: Direct enrichment using ReactomePA

### 6. Gene Set Enrichment Analysis
- **Standard GSEA**: Ranked analysis with GO terms
- **MSigDB GSEA**: Comprehensive analysis across all MSigDB collections

### 7. Network Analysis
- Identifies protein-protein interactions using HumanNet
- Calculates network statistics
- Identifies hub genes and subnetworks

### 8. Summary Report
- Compiles analysis statistics
- Generates summary tables

## Troubleshooting

### Common Issues

**Error: "cannot open file 'comparisons.csv'"**
- Solution: Ensure the comparison file exists and the path is correct
- If running without arguments, create a `comparisons.csv` in the working directory

**Error: "Package 'X' is not available"**
- Solution: Install the missing package using BiocManager or install.packages()

**Warning: "No network interactions found"**
- Cause: Either HumanNet database not available or no interactions among DEGs
- Solution: Download HumanNet-XC.tsv and update the path in the script

**Error: "replacement has X rows, data has Y"**
- Cause: Mismatch between count matrix and condition file samples
- Solution: Ensure sample names match exactly between files

**pathfindR returns empty results**
- Cause: Too few genes or genes not in pathway databases
- Solution: This is normal for some datasets; check other enrichment results

### Memory Issues

For large datasets (>50,000 genes or >1,000 samples):
- Increase R memory limit: `memory.limit(size = 16000)` (Windows)
- Run on a server with more RAM
- Consider filtering low-count genes before analysis

## Citation

If you use this pipeline in your research, please cite the following tools:

### DESeq2
Love, M.I., Huber, W., Anders, S. (2014) Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology, 15:550.

### clusterProfiler
Yu, G., Wang, L.G., Han, Y., & He, Q.Y. (2012). clusterProfiler: an R package for comparing biological themes among gene clusters. OMICS: A Journal of Integrative Biology, 16(5), 284-287.

### pathfindR
Ulgen, E., Ozisik, O., & Sezerman, O. U. (2019). pathfindR: An R package for comprehensive identification of enriched pathways in omics data through active subnetworks. Frontiers in Genetics, 10, 858.

### ReactomePA
Yu, G., & He, Q. Y. (2016). ReactomePA: an R/Bioconductor package for reactome pathway analysis and visualization. Molecular BioSystems, 12(2), 477-479.

### MSigDB
Liberzon, A., et al. (2015). The Molecular Signatures Database Hallmark Gene Set Collection. Cell Systems, 1(6), 417-425.

## License

This project is licensed under the MIT License - see the LICENSE file for details.

## Author

**Sebastian Solano**

## Support

For questions, issues, or suggestions:
- Open an issue on GitHub

---

**Last Updated:** November 2024
**Version:** 2.0
