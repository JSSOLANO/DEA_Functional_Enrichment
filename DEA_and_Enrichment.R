################################################################################
# Differential Expression Analysis (DEA) and Functional Enrichment Pipeline
#
# Description:
#   Comprehensive pipeline for analyzing RNA-seq data including:
#   - Differential expression analysis using DESeq2
#   - Gene Ontology (GO) enrichment analysis
#   - KEGG pathway enrichment
#   - Reactome pathway enrichment
#   - Gene Set Enrichment Analysis (GSEA)
#   - MSigDB enrichment analysis
#   - Network interaction analysis
#
# Author: Sebastian Solano
# Created: 2024
# Version: 2.0
#
# Usage:
#   Rscript DEA_and_Enrichment.R <comparison_file.csv>
#
# Input:
#   CSV file with three columns:
#     1. raw_count_file: Path to raw count matrix (CSV format)
#     2. condition_file: Path to sample condition metadata (CSV format)
#     3. output_path: Directory where results will be saved
#
# Output:
#   Creates organized folders with:
#     - DESeq2 results and volcano plots
#     - GO enrichment results and visualizations
#     - Pathway enrichment analyses (KEGG, Reactome)
#     - GSEA results
#     - Network analysis results
#     - Summary statistics
################################################################################

# ============================================================================
# SECTION 1: PACKAGE INSTALLATION (uncomment if needed)
# ============================================================================

if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("DESeq2")
BiocManager::install("AnnotationDbi")
BiocManager::install("org.Hs.eg.db")
BiocManager::install("clusterProfiler")
BiocManager::install("DOSE")
BiocManager::install("pathview")
BiocManager::install("EnsDb.Hsapiens.v86")
BiocManager::install("pathfindR")
BiocManager::install("GOfuncR")
BiocManager::install("ReactomePA")
BiocManager::install("msigdbr")
install.packages("igraph")
install.packages("tidyverse")

# ============================================================================
# SECTION 2: LOAD REQUIRED LIBRARIES
# ============================================================================

library(org.Hs.eg.db)
suppressPackageStartupMessages({
  library(ggplot2)
  library(DESeq2)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(tidyverse)
  library(tidyr)
  library(clusterProfiler)
  library(DOSE)
  library(pathview)
  library(EnsDb.Hsapiens.v86)
  library(pathfindR)
  library(GOfuncR)
  library(igraph)
  library(ReactomePA)
  library(msigdbr)
})

# ============================================================================
# SECTION 3: CONFIGURATION PARAMETERS
# ============================================================================

# Statistical thresholds
PVALUE_CUTOFF <- 0.05
LOG2FC_CUTOFF <- 2

# Visualization parameters
PLOT_WIDTH <- 400
PLOT_HEIGHT <- 700
PLOT_FONT_SIZE <- 14

# GSEA parameters
GSEA_MIN_SIZE <- 100
GSEA_MAX_SIZE <- 500

# Pathway parameters
PATHWAY_MIN_SIZE <- 10
PATHWAY_MAX_SIZE <- 500

# MSigDB collections to analyze
MSIGDB_COLLECTIONS <- c('H', 'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8')

# ============================================================================
# SECTION 4: LOAD INPUT DATA
# ============================================================================

# Parse command line arguments or use default file
args <- commandArgs(trailingOnly = TRUE)

if (length(args) > 0) {
  comparisons <- read.csv(file = args[1], header = TRUE)
} else {
  # Default comparison file (update path as needed)
  comparisons <- read.csv(
    file = "comparisons.csv",
    header = TRUE
  )
}

# ============================================================================
# SECTION 5: MAIN ANALYSIS LOOP
# ============================================================================

for (comparison_idx in 1:nrow(comparisons)) {

  cat("\n")
  cat("================================================================================\n")
  cat(sprintf("Processing comparison %d of %d\n", comparison_idx, nrow(comparisons)))
  cat("================================================================================\n")

  # --------------------------------------------------------------------------
  # 5.1: Extract file paths and parameters
  # --------------------------------------------------------------------------

  raw_count_file <- comparisons[comparison_idx, 1]
  condition_file <- comparisons[comparison_idx, 2]
  output_path <- comparisons[comparison_idx, 3]

  # Extract analysis name from raw count filename
  analysis_name <- basename(raw_count_file)
  analysis_name <- strsplit(analysis_name, split = "_RAW.csv")[[1]][1]

  cat(sprintf("Analysis name: %s\n", analysis_name))
  cat(sprintf("Raw counts: %s\n", raw_count_file))
  cat(sprintf("Conditions: %s\n", condition_file))
  cat(sprintf("Output path: %s\n\n", output_path))

  # --------------------------------------------------------------------------
  # 5.2: Load and prepare data
  # --------------------------------------------------------------------------

  # Load sample conditions
  conditions <- read.csv(file = condition_file, row.names = "samples")

  # Load raw count matrix
  raw_counts <- as.matrix(read.csv(
    file = raw_count_file,
    check.names = FALSE,
    row.names = 1
  ))

  # Transpose and reorder to match condition file
  raw_counts <- t(raw_counts)
  raw_counts <- raw_counts[, rownames(conditions)]

  # --------------------------------------------------------------------------
  # 5.3: Differential Expression Analysis with DESeq2
  # --------------------------------------------------------------------------

  cat("Running DESeq2 differential expression analysis...\n")

  # Create DESeq2 dataset
  dds <- DESeqDataSetFromMatrix(
    countData = raw_counts,
    colData = conditions,
    design = ~ condition
  )

  # Set control as reference level
  dds$condition <- relevel(dds$condition, ref = "Control")

  # Run DESeq2 analysis
  dds <- DESeq(dds)
  results_dds <- results(dds)

  # Order by adjusted p-value
  results_ordered <- results_dds[order(results_dds$padj), ]
  results_ordered$gene <- row.names(results_ordered)
  rownames(results_ordered) <- NULL

  # Filter by fold change
  results_fc_filtered <- results_ordered[
    !is.na(results_ordered$log2FoldChange) &
    (abs(results_ordered$log2FoldChange) >= LOG2FC_CUTOFF),
  ]

  # Clean ENSEMBL IDs (remove version numbers)
  results_ordered$gene <- sapply(
    strsplit(results_ordered$gene, "[.]"),
    `[`,
    1
  )

  # Filter by p-value and fold change
  results_significant <- subset(
    results_fc_filtered,
    padj < PVALUE_CUTOFF
  )
  results_significant$gene <- sapply(
    strsplit(results_significant$gene, "[.]"),
    `[`,
    1
  )

  # --------------------------------------------------------------------------
  # 5.4: Save DESeq2 results
  # --------------------------------------------------------------------------

  deseq_folder <- file.path(output_path, paste0(analysis_name, "_deseq"))
  dir.create(deseq_folder, showWarnings = FALSE, recursive = TRUE)

  # Save significant results
  write.csv(
    as.data.frame(results_significant),
    file = file.path(
      deseq_folder,
      paste0(analysis_name, "_p-value-005_log1.csv")
    ),
    row.names = FALSE
  )

  # Save all results without cutoff
  write.csv(
    as.data.frame(results_ordered),
    file = file.path(
      deseq_folder,
      paste0(analysis_name, "_not_cutoff.csv")
    ),
    row.names = FALSE
  )

  cat(sprintf("  Found %d significant genes\n", nrow(results_significant)))

  # --------------------------------------------------------------------------
  # 5.5: Generate Volcano Plot
  # --------------------------------------------------------------------------

  cat("Generating volcano plot...\n")

  volcano_data <- read.csv(
    file.path(deseq_folder, paste0(analysis_name, "_not_cutoff.csv"))
  )
  volcano_data <- volcano_data[!duplicated(volcano_data$gene), ]
  rownames(volcano_data) <- volcano_data$gene

  # Classify genes as UP/DOWN/NO regulation
  volcano_data$Expression <- "NO"
  volcano_data$Expression[
    volcano_data$log2FoldChange > LOG2FC_CUTOFF &
    volcano_data$padj < PVALUE_CUTOFF
  ] <- "UP"
  volcano_data$Expression[
    volcano_data$log2FoldChange < -LOG2FC_CUTOFF &
    volcano_data$padj < PVALUE_CUTOFF
  ] <- "DOWN"

  # Create volcano plot
  volcano_plot <- ggplot(
    data = volcano_data,
    aes(x = log2FoldChange, y = -log10(padj), col = Expression)
  ) +
    geom_point() +
    theme_minimal() +
    geom_vline(xintercept = c(-LOG2FC_CUTOFF, LOG2FC_CUTOFF), col = "red") +
    geom_hline(yintercept = -log10(PVALUE_CUTOFF), col = "red") +
    scale_color_manual(values = c("DOWN" = "blue", "NO" = "black", "UP" = "red")) +
    ggtitle(paste0(analysis_name, " - Differential Expression")) +
    theme(plot.title = element_text(hjust = 0.5))

  ggsave(
    filename = file.path(deseq_folder, paste0(analysis_name, "_volcano_plot.pdf")),
    plot = volcano_plot
  )

  # --------------------------------------------------------------------------
  # 5.6: Gene Annotation
  # --------------------------------------------------------------------------

  cat("Annotating genes...\n")

  genes_df <- results_significant %>%
    rownames_to_column(var = "gene") %>%
    as_tibble()

  # Map ENSEMBL IDs to gene symbols and other annotations
  annotations <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = genes_df$gene,
    columns = c("ENSEMBL", "GENENAME", "ENTREZID", "SYMBOL"),
    keytype = "ENSEMBL"
  )

  # Remove duplicates and NA values
  annotations <- annotations[!duplicated(annotations$ENSEMBL), ]
  annotations <- na.omit(annotations)

  # Merge annotations with expression data
  colnames(genes_df)[1] <- "ENSEMBL"
  annotated_genes <- merge(annotations, genes_df, by = "ENSEMBL")

  # Separate upregulated and downregulated genes
  upregulated_genes <- annotated_genes[
    annotated_genes$log2FoldChange >= LOG2FC_CUTOFF,
  ]
  downregulated_genes <- annotated_genes[
    annotated_genes$log2FoldChange <= -LOG2FC_CUTOFF,
  ]

  # Save gene lists
  write.csv(
    upregulated_genes,
    file = file.path(deseq_folder, paste0(analysis_name, "_upregulated_genes.csv")),
    row.names = FALSE
  )
  write.csv(
    downregulated_genes,
    file = file.path(deseq_folder, paste0(analysis_name, "_downregulated_genes.csv")),
    row.names = FALSE
  )

  cat(sprintf("  Upregulated genes: %d\n", nrow(upregulated_genes)))
  cat(sprintf("  Downregulated genes: %d\n", nrow(downregulated_genes)))

  # ==========================================================================
  # SECTION 6: GENE ONTOLOGY ENRICHMENT ANALYSIS
  # ==========================================================================

  cat("\nPerforming GO enrichment analysis...\n")

  go_folder <- file.path(output_path, paste0(analysis_name, "_go_results"))
  dir.create(go_folder, showWarnings = FALSE, recursive = TRUE)

  # GO enrichment for all significant genes
  go_all <- enrichGO(
    gene = annotated_genes$ENSEMBL,
    keyType = "ENSEMBL",
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05,
    readable = TRUE
  )

  # GO enrichment for upregulated genes
  go_up <- enrichGO(
    gene = upregulated_genes$ENSEMBL,
    keyType = "ENSEMBL",
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05,
    readable = TRUE
  )

  # GO enrichment for downregulated genes
  go_down <- enrichGO(
    gene = downregulated_genes$ENSEMBL,
    keyType = "ENSEMBL",
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05,
    readable = TRUE
  )

  # Convert to dataframes
  go_results_all <- data.frame(go_all)
  go_results_up <- data.frame(go_up)
  go_results_down <- data.frame(go_down)

  # Save GO results
  write.csv(
    go_results_up,
    file = file.path(go_folder, paste0(analysis_name, "_GO_upregulated.csv")),
    row.names = FALSE
  )
  write.csv(
    go_results_down,
    file = file.path(go_folder, paste0(analysis_name, "_GO_downregulated.csv")),
    row.names = FALSE
  )
  write.csv(
    go_results_all,
    file = file.path(go_folder, paste0(analysis_name, "_GO_all.csv")),
    row.names = FALSE
  )

  cat(sprintf("  GO terms (upregulated): %d\n", nrow(go_results_up)))
  cat(sprintf("  GO terms (downregulated): %d\n", nrow(go_results_down)))

  # Generate GO dotplots
  if (nrow(go_results_up) >= 1) {
    plot_go_up <- dotplot(go_up, showCategory = 20, font.size = PLOT_FONT_SIZE)
    png(
      filename = file.path(go_folder, paste0(analysis_name, "_GO_upregulated_plot.png")),
      width = PLOT_WIDTH,
      height = PLOT_HEIGHT
    )
    plot(plot_go_up)
    dev.off()
  }

  if (nrow(go_results_down) >= 1) {
    plot_go_down <- dotplot(go_down, showCategory = 20, font.size = PLOT_FONT_SIZE)
    png(
      filename = file.path(go_folder, paste0(analysis_name, "_GO_downregulated_plot.png")),
      width = PLOT_WIDTH,
      height = PLOT_HEIGHT
    )
    plot(plot_go_down)
    dev.off()
  }

  # ==========================================================================
  # SECTION 7: KEGG PATHWAY ENRICHMENT ANALYSIS
  # ==========================================================================

  cat("\nPerforming KEGG pathway enrichment...\n")

  pathway_folder <- file.path(
    output_path,
    paste0(analysis_name, "_pathway_enrichment")
  )
  dir.create(pathway_folder, showWarnings = FALSE, recursive = TRUE)

  # Prepare data for pathfindR (upregulated)
  pathfinder_up <- upregulated_genes[, c('SYMBOL', 'log2FoldChange', 'padj')]

  pathway_up <- tryCatch(
    {
      run_pathfindR(pathfinder_up, p_val_threshold = PVALUE_CUTOFF)
    },
    error = function(e) {
      data.frame()
    },
    warning = function(w) {
      data.frame()
    }
  )

  # Clean up temporary files
  unlink("pathfindR_Results", recursive = TRUE)

  # Save pathway results
  write.csv(
    pathway_up,
    file = file.path(pathway_folder, paste0(analysis_name, "_pathway_upregulated.csv")),
    row.names = FALSE
  )

  # Generate pathway plot (upregulated)
  if (nrow(pathway_up) > 0) {
    plot_path_up <- enrichment_chart(pathway_up[1:min(10, nrow(pathway_up)), ])
    png(
      filename = file.path(
        pathway_folder,
        paste0(analysis_name, "_pathway_upregulated_plot.png")
      ),
      width = PLOT_WIDTH,
      height = PLOT_HEIGHT
    )
    plot(plot_path_up)
    dev.off()
  }

  # Prepare data for pathfindR (downregulated)
  pathfinder_down <- downregulated_genes[, c('SYMBOL', 'log2FoldChange', 'padj')]

  pathway_down <- tryCatch(
    {
      run_pathfindR(pathfinder_down, p_val_threshold = PVALUE_CUTOFF)
    },
    error = function(e) {
      data.frame()
    },
    warning = function(w) {
      data.frame()
    }
  )

  # Clean up temporary files
  unlink("pathfindR_Results", recursive = TRUE)

  # Save pathway results
  write.csv(
    pathway_down,
    file = file.path(pathway_folder, paste0(analysis_name, "_pathway_downregulated.csv")),
    row.names = FALSE
  )

  # Generate pathway plot (downregulated)
  if (nrow(pathway_down) > 0) {
    plot_path_down <- enrichment_chart(pathway_down[1:min(10, nrow(pathway_down)), ])
    png(
      filename = file.path(
        pathway_folder,
        paste0(analysis_name, "_pathway_downregulated_plot.png")
      ),
      width = PLOT_WIDTH,
      height = PLOT_HEIGHT
    )
    plot(plot_path_down)
    dev.off()
  }

  cat(sprintf("  KEGG pathways (upregulated): %d\n", nrow(pathway_up)))
  cat(sprintf("  KEGG pathways (downregulated): %d\n", nrow(pathway_down)))

  # ==========================================================================
  # SECTION 8: REACTOME PATHWAY ENRICHMENT ANALYSIS
  # ==========================================================================

  cat("\nPerforming Reactome pathway enrichment...\n")

  reactome_folder <- file.path(
    output_path,
    paste0(analysis_name, "_reactome_pathway_enrichment")
  )
  dir.create(reactome_folder, showWarnings = FALSE, recursive = TRUE)

  # Get ENTREZ IDs for upregulated genes
  entrez_up <- upregulated_genes$ENTREZID[!is.na(upregulated_genes$ENTREZID)]

  reactome_up <- tryCatch(
    {
      enrichPathway(
        gene = entrez_up,
        organism = "human",
        minGSSize = PATHWAY_MIN_SIZE,
        maxGSSize = PATHWAY_MAX_SIZE
      )
    },
    error = function(e) {
      data.frame()
    },
    warning = function(w) {
      data.frame()
    }
  )

  # Save Reactome results
  write.csv(
    data.frame(reactome_up),
    file = file.path(
      reactome_folder,
      paste0(analysis_name, "_reactome_upregulated.csv")
    ),
    row.names = FALSE
  )

  # Generate Reactome plot (upregulated)
  if (nrow(reactome_up) > 0) {
    plot_reactome_up <- barplot(reactome_up, showCategory = 20)
    png(
      filename = file.path(
        reactome_folder,
        paste0(analysis_name, "_reactome_upregulated_plot.png")
      ),
      width = PLOT_WIDTH,
      height = PLOT_HEIGHT
    )
    plot(plot_reactome_up)
    dev.off()
  }

  # Get ENTREZ IDs for downregulated genes
  entrez_down <- downregulated_genes$ENTREZID[!is.na(downregulated_genes$ENTREZID)]

  reactome_down <- tryCatch(
    {
      enrichPathway(
        gene = entrez_down,
        organism = "human",
        minGSSize = PATHWAY_MIN_SIZE,
        maxGSSize = PATHWAY_MAX_SIZE
      )
    },
    error = function(e) {
      data.frame()
    },
    warning = function(w) {
      data.frame()
    }
  )

  # Save Reactome results
  write.csv(
    data.frame(reactome_down),
    file = file.path(
      reactome_folder,
      paste0(analysis_name, "_reactome_downregulated.csv")
    ),
    row.names = FALSE
  )

  # Generate Reactome plot (downregulated)
  if (nrow(reactome_down) > 0) {
    plot_reactome_down <- barplot(reactome_down, showCategory = 20)
    png(
      filename = file.path(
        reactome_folder,
        paste0(analysis_name, "_reactome_downregulated_plot.png")
      ),
      width = PLOT_WIDTH,
      height = PLOT_HEIGHT
    )
    plot(plot_reactome_down)
    dev.off()
  }

  cat(sprintf("  Reactome pathways (upregulated): %d\n", nrow(reactome_up)))
  cat(sprintf("  Reactome pathways (downregulated): %d\n", nrow(reactome_down)))

  # ==========================================================================
  # SECTION 9: GENE SET ENRICHMENT ANALYSIS (GSEA)
  # ==========================================================================

  cat("\nPerforming GSEA analysis...\n")

  # Prepare data for GSEA
  gsea_input <- read.csv(
    file.path(deseq_folder, paste0(analysis_name, "_not_cutoff.csv"))
  )
  gsea_input <- gsea_input[!duplicated(gsea_input$gene), ]

  # Annotate genes
  gsea_genes <- gsea_input %>%
    rownames_to_column() %>%
    as_tibble()

  gsea_annotations <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = gsea_genes$gene,
    columns = c("ENSEMBL", "GENENAME", "ENTREZID", "SYMBOL"),
    keytype = "ENSEMBL"
  )

  # Remove duplicates and NA values
  gsea_annotations <- gsea_annotations[
    !duplicated(gsea_annotations$ENSEMBL),
  ]
  gsea_annotations <- na.omit(gsea_annotations)

  # Merge with expression data
  colnames(gsea_input)[7] <- "ENSEMBL"
  gsea_data <- merge(gsea_annotations, gsea_input, by = "ENSEMBL")

  # Create ranked gene list
  fold_changes <- gsea_data$log2FoldChange
  names(fold_changes) <- gsea_data$ENSEMBL
  fold_changes <- sort(fold_changes, decreasing = TRUE)

  # Run GSEA
  gsea_result <- gseGO(
    geneList = fold_changes,
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    keyType = "ENSEMBL",
    minGSSize = GSEA_MIN_SIZE,
    maxGSSize = GSEA_MAX_SIZE,
    pvalueCutoff = PVALUE_CUTOFF,
    verbose = FALSE
  )

  # Generate GSEA plot
  gsea_plot <- dotplot(
    gsea_result,
    showCategory = 10,
    split = ".sign",
    font.size = 8
  ) + facet_grid(. ~ .sign)

  # Save GSEA results
  gsea_folder <- file.path(output_path, paste0(analysis_name, "_gsea_enrichment"))
  dir.create(gsea_folder, showWarnings = FALSE, recursive = TRUE)

  write.csv(
    gsea_result@result,
    file = file.path(gsea_folder, paste0(analysis_name, "_gsea.csv")),
    row.names = FALSE
  )

  png(
    filename = file.path(gsea_folder, paste0(analysis_name, "_gsea_plot.png")),
    width = PLOT_WIDTH,
    height = PLOT_HEIGHT
  )
  plot(gsea_plot)
  dev.off()

  cat(sprintf("  GSEA terms identified: %d\n", nrow(gsea_result@result)))

  # ==========================================================================
  # SECTION 10: MSigDB GSEA ANALYSIS
  # ==========================================================================

  cat("\nPerforming MSigDB GSEA analysis...\n")

  # Prepare ranked gene list for MSigDB
  msigdb_gene_list <- results_ordered$log2FoldChange
  names(msigdb_gene_list) <- results_ordered$gene
  msigdb_gene_list <- sort(msigdb_gene_list, decreasing = TRUE)

  # Create output folder
  msigdb_folder <- file.path(
    output_path,
    paste0(analysis_name, "_GSEA-MSigDB_enrichment")
  )
  dir.create(msigdb_folder, showWarnings = FALSE, recursive = TRUE)

  # Analyze each MSigDB collection
  for (collection in MSIGDB_COLLECTIONS) {
    cat(sprintf("  Processing MSigDB collection: %s\n", collection))

    # Get gene sets for this collection
    gene_sets <- msigdbr(species = "Homo sapiens", category = collection)

    # Run GSEA
    msigdb_gsea <- GSEA(
      geneList = msigdb_gene_list,
      pvalueCutoff = PVALUE_CUTOFF,
      TERM2GENE = gene_sets[, c("gs_name", "ensembl_gene")]
    )

    # Convert to dataframe
    msigdb_results <- as.data.frame(msigdb_gsea)

    # Add gene set descriptions
    gene_set_info <- as.data.frame(gene_sets)[, c("gs_name", "gs_description")]
    gene_set_info <- gene_set_info[!duplicated(gene_set_info$gs_name), ]

    msigdb_results <- merge(
      x = msigdb_results,
      y = gene_set_info,
      by.x = "ID",
      by.y = "gs_name"
    )
    msigdb_results <- msigdb_results[!duplicated(msigdb_results$ID), ]

    # Save results
    write.csv(
      msigdb_results,
      file.path(msigdb_folder, paste0("collection_", collection, ".csv")),
      row.names = FALSE
    )

    # Generate plot if results exist
    if (nrow(msigdb_results) >= 1) {
      msigdb_plot <- dotplot(
        msigdb_gsea,
        showCategory = 10,
        split = ".sign",
        font.size = 8
      ) + facet_grid(. ~ .sign)

      png(
        filename = file.path(
          msigdb_folder,
          paste0("collection_", collection, ".png")
        ),
        width = PLOT_WIDTH,
        height = PLOT_HEIGHT
      )
      plot(msigdb_plot)
      dev.off()
    }
  }

  # ==========================================================================
  # SECTION 11: NETWORK ANALYSIS
  # ==========================================================================

  cat("\nPerforming network analysis...\n")

  # Note: HumanNet database path needs to be configured
  humannet_path <- "HumanNet-XC.tsv"  # Update this path as needed

  if (file.exists(humannet_path)) {
    # Load HumanNet database
    humannet <- read.csv(
      file = humannet_path,
      sep = '\t',
      header = FALSE
    )
    colnames(humannet) <- c("gene_1", "gene_2", "score")

    # Get ENTREZ IDs of significant genes
    entrez_list <- as.list(annotated_genes$ENTREZID)

    # Find interactions among our genes
    network_edges <- data.frame()

    for (i in 1:nrow(humannet)) {
      gene_1 <- humannet[i, 1]
      gene_2 <- humannet[i, 2]

      if ((gene_1 %in% entrez_list) & (gene_2 %in% entrez_list)) {
        network_edges <- rbind(network_edges, humannet[i, ])
      }
    }

    if (nrow(network_edges) > 0) {
      # Annotate with gene symbols
      symbols_1 <- AnnotationDbi::select(
        org.Hs.eg.db,
        keys = as.character(network_edges$gene_1),
        columns = c("SYMBOL"),
        keytype = "ENTREZID"
      )

      symbols_2 <- AnnotationDbi::select(
        org.Hs.eg.db,
        keys = as.character(network_edges$gene_2),
        columns = c("SYMBOL"),
        keytype = "ENTREZID"
      )

      network_edges["symbol_1"] <- symbols_1$SYMBOL
      network_edges["symbol_2"] <- symbols_2$SYMBOL

      # Create output folder
      network_folder <- file.path(
        output_path,
        paste0(analysis_name, "_network_interaction")
      )
      dir.create(network_folder, showWarnings = FALSE, recursive = TRUE)

      # Save network data
      write.csv(
        network_edges,
        file = file.path(network_folder, paste0(analysis_name, "_network_data.csv")),
        row.names = FALSE
      )

      # Create network graph
      graph_data <- network_edges[c("symbol_1", "symbol_2")]
      weights <- network_edges$score

      network_graph <- graph_from_data_frame(graph_data, directed = FALSE)
      E(network_graph)$weight <- weights

      # Generate network visualizations
      pdf(file.path(network_folder, paste0(analysis_name, "_network_plots.pdf")))

      # Plot full network
      plot(network_graph, main = "Full Gene Interaction Network")

      # Calculate node degrees
      node_degrees <- degree(network_graph)
      write.csv(
        as.data.frame(node_degrees),
        file = file.path(network_folder, "node_degrees.csv"),
        row.names = TRUE
      )

      # Plot most connected node subnetwork
      most_connected_node <- which.max(node_degrees)
      neighbors <- neighbors(network_graph, V(network_graph)[most_connected_node])
      subnetwork_nodes <- c(neighbors, V(network_graph)[most_connected_node])
      subnetwork <- induced_subgraph(network_graph, vids = subnetwork_nodes)

      plot(subnetwork, main = "Most Connected Gene Network")

      dev.off()

      # Save network statistics
      network_stats_file <- file(
        file.path(network_folder, "network_statistics.txt"),
        "w"
      )

      cat("NETWORK STATISTICS\n\n", file = network_stats_file)
      cat("Number of edges: ", gsize(network_graph), "\n", file = network_stats_file)
      cat("Number of nodes: ", gorder(network_graph), "\n", file = network_stats_file)
      cat("\nArticulation points:\n", file = network_stats_file)
      cat(
        articulation_points(network_graph)$name,
        sep = ", ",
        file = network_stats_file
      )

      close(network_stats_file)

      cat(sprintf("  Network nodes: %d\n", gorder(network_graph)))
      cat(sprintf("  Network edges: %d\n", gsize(network_graph)))
    } else {
      cat("  No network interactions found\n")
    }
  } else {
    cat("  HumanNet database not found. Skipping network analysis.\n")
    cat(sprintf("  Please download HumanNet-XC.tsv and update the path at line %d\n", 777))
  }

  # ==========================================================================
  # SECTION 12: GENERATE SUMMARY REPORT
  # ==========================================================================

  cat("\nGenerating summary report...\n")

  # Create summary table
  summary_table <- matrix(
    c(
      sum(conditions$condition != "Control"),
      sum(conditions$condition == "Control"),
      nrow(upregulated_genes),
      nrow(downregulated_genes),
      nrow(go_results_up),
      nrow(go_results_down),
      nrow(pathway_up),
      nrow(pathway_down),
      resultsNames(dds)[2]
    ),
    ncol = 1,
    byrow = TRUE
  )

  colnames(summary_table) <- c("Count")
  rownames(summary_table) <- c(
    "Treatment samples",
    "Control samples",
    "Upregulated genes",
    "Downregulated genes",
    "GO terms (upregulated)",
    "GO terms (downregulated)",
    "KEGG pathways (upregulated)",
    "KEGG pathways (downregulated)",
    "Comparison"
  )

  # Save summary
  write.csv(
    as.table(summary_table),
    file = file.path(output_path, paste0(analysis_name, "_summary.csv"))
  )

  cat("\n")
  cat("Analysis complete!\n")
  cat("Results saved to:", output_path, "\n")
  cat("\n")
}

cat("\n")
cat("================================================================================\n")
cat("ALL ANALYSES COMPLETED SUCCESSFULLY\n")
cat("================================================================================\n")
