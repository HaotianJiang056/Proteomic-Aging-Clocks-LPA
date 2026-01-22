# LPA-Augmented Organ Enrichment Framework

This repository contains the R implementation of the **Latent Profile Analysis (LPA)-augmented enrichment strategy** used to identify organ-enriched and cross-organ cooperative proteins in plasma proteomics.

## Overview
Current methodologies for organ-specific aging clocks often rely on rigid expression thresholds that ignore proteins shared across multiple organs. Our framework uses LPA to model latent expression patterns across GTEx tissues, recovering "cross-organ cooperative proteins" that contribute to systemic aging trajectories.

## Requirements
- R (>= 4.0.0)
- Packages: `mclust`, `boot`, `dplyr`, `parallel`, `openxlsx`

## Data Preparation
1. **GTEx Data**: Download the GTEx v8 TPM expression matrix (`GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct`) and Sample Attributes file from the [GTEx Portal](https://gtexportal.org/).
2. **Gene List**: Provide a CSV file named `target_genes.csv` with a column `gene` containing the Ensembl IDs or Gene Symbols matching the GTEx matrix.

## Usage

### Step 1: LPA Modeling
Run `01_run_lpa_modeling.R` to perform the statistical clustering.
- This script scales the expression data for each gene.
- It fits Gaussian Mixture Models (1 to 10 classes).
- It calculates the Fold Change (FC) and 95% Confidence Intervals (via bootstrapping) between latent classes.
- **Output**: Per-gene CSV files containing sample classifications and fold-change statistics.

### Step 2: Enrichment Identification
Run `02_identify_enriched_genes.R` to identify organ-specific signals.
- **Logic**: A gene is called "organ-enriched" if it belongs to a "High" latent class (Fold Change > 150 vs. baseline) and maintains consistency ($\ge 95\%$ of samples) within that organ's tissues.
- **Cooperative Proteins**: Genes satisfying this for multiple organs are identified as cross-organ cooperative proteins.
- **Output**: A summary Excel file mapping genes to 11 organ systems.

## Citation
If you use this code, please cite:
