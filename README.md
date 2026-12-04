Single-cell RNA-seq Analysis Code
 
Introduction
 
This repository contains the full analysis code for single-cell RNA sequencing (scRNA-seq) data, including raw data quality control, standard data processing, cell clustering, cell annotation, differential gene analysis, functional enrichment and result visualization.
 
The pipeline is based on 10X Genomics single-cell data, fully reproducible, and used for tumor immune microenvironment research.
 
Environment Requirements
 
R version: ≥4.1.0
Core packages:
Seurat, tidyverse, dplyr, patchwork, ggpubr, clusterProfiler, SingleR, celldex
 
Analysis Workflow
 
1. Quality control: filter low-quality cells, remove doublets, calculate mitochondrial ratio
2. Normalization, PCA and UMAP dimensionality reduction
3. Unsupervised cell clustering
4. Automatic and manual cell type annotation
5. Differential expression gene (DEG) analysis between clusters/groups
6. GO/KEGG/GSEA functional enrichment analysis
7. Statistical analysis and visualization of all figures
 
File Description
 
plaintext
  
01_QC_filter.R        # Raw data quality control
02_norm_pca_umap.R    # Normalization and dimension reduction
03_clustering.R       # Cell clustering
04_cell_annotation.R  # Cell type annotation
05_DEG_analysis.R     # Differentially expressed genes analysis
06_enrichment.R       # Functional enrichment analysis
07_plot_figure.R     # Visualization code
data/                 # Seurat object and intermediate files
figure/               # Output plots
result/               # Statistical analysis results
 
 
Usage
 
1. Place raw 10X data or seurat object into the  data  folder
2. Run scripts sequentially by number order
3. All thresholds and parameters are fixed for reproducibility
 
Standard Thresholds
 
- min.genes: 200
- max.genes: 6000
- mitochondrial ratio < 10%
- PCA dims: 1:30
- clustering resolution: adjustable
 
Data Availability
 
Raw sequencing data will be submitted to GEO/SRA after manuscript acceptance.
 
Author
 
All analysis codes are original and reproducible.
