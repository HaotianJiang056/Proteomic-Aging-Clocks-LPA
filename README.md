# Cross-organ cooperative proteins in plasma proteomics enhance aging clocks and disease risk prediction

This repository contains the source code and implementation framework for constructing organ-specific proteomic aging clocks using an **LPA-augmented enrichment strategy**. This approach identifies both organ-restricted signals and cross-organ cooperative proteins to improve biological age estimation and clinical risk stratification.



## Overview
Biological aging is a systemic but asynchronous process. Current proteomic aging clocks often rely on rigid expression thresholds, which may discard proteins shared across multiple tissues that contribute significantly to organ function. 

Our framework addresses these limitations by:
* **Identifying Cooperative Proteins**: Utilizing Latent Profile Analysis (LPA) to recover 244 cross-organ cooperative proteins that conventional single-tissue filters often omit.
* **Systematic Benchmarking**: Comparing sparse linear regression (LASSO) with nonlinear algorithms (LightGBM) under a uniform survival-analysis framework.
* **Clinical Prioritization**: Shifting optimization from simple chronological age-fitting to the discrimination of 27 age-related outcomes.

---

## Repository Structure

The repository is organized into three core modules, each with its own specific scripts and detailed documentation:

### 📂 [/LPA/](./LPA/)
*Focus: Identification of organ-enriched and multi-organ cooperative proteins.*
* `01_run_lpa_modeling.R`: Performs model-based Gaussian mixture modeling on GTEx v8 tissue expression data.
* `02_identify_enriched_genes.R`: Applies a $\ge 95\%$ consistency criterion and a 150-fold change threshold to define organ-enriched panels.
* **README**: Details on the LPA class dichotomization and tissue-to-organ mapping.

### 📂 [/LASSO/](./LASSO/)
*Focus: Linear aging clocks with significance-based penalty weighting.*
* `03_debiased_lasso_inference.py`: Calculates feature-specific $q$-values (FDR-BH) via debiased inference for proteins validated in prior literature.
* `04_weighted_lasso_modeling.py`: Trains clocks using weighted L1-penalties and computes standardized AgeGaps.
* **README**: Mathematical definition of weighted penalties and the OLS-adjustment logic for AgeGap.

### 📂 [/LightGBM/](./LightGBM/)
*Focus: Nonlinear aging clocks with hybrid feature selection.*
* `05_lightgbm_pipeline.py`: Combines Boruta feature selection for LPA-derived proteins with the fixed inclusion of validated markers from Oh et al. (2025).
* **README**: Explanation of Bayesian hyperparameter optimization via Optuna and the implementation of nonlinear gradient-boosted trees.

---

## Technical Highlights

### 1. AgeGap Definition
The **AgeGap** is defined as the standardized residual of predicted age after adjusting for chronological age using Ordinary Least Squares (OLS) regression:
$$AgeGap = Z\text{-score}(Age_{predicted} - [a \cdot Age_{chronological} + b])$$
This standardized metric removes linear age trends and allows for comparability across diverse organ systems.

### 2. Validation Strategy
To ensure robustness and minimize site-specific confounding, we utilize a **center-level split** within the UK Biobank:
* **Training**: 11 recruitment centers.
* **Testing**: 11 independent, held-out recruitment centers.



### 3. Hybrid Feature Selection (LightGBM)
For nonlinear models, we apply a hybrid strategy to balance discovery with established biology:
* **LPA Proteins**: Screened via **Boruta** to retain only "all-relevant" features.
* **Validated Proteins**: Non-zero weight proteins from Oh et al. (2025) are compulsorily retained to preserve canonical organ signals.

---

## Requirements

### R (>= 4.0.0)
* `mclust`: For model-based Gaussian finite mixture modeling.
* `boot`: For bootstrapping fold-change confidence intervals.
* `dplyr`, `tidyr`, `openxlsx`: For data management and formatting.

### Python (>= 3.8)
* `lightgbm`: For the gradient boosting framework.
* `shaphypetune`: For the implementation of BoostBoruta.
* `optuna`: For Bayesian hyperparameter optimization.
* `scikit-learn`, `statsmodels`: For LASSO regression and OLS residual analysis.

---

## Data Availability
* **Primary Data**: UK Biobank plasma proteomics quantified on the Olink Explore 3072 platform. Available to qualified researchers upon application (https://www.ukbiobank.ac.uk/).
* **Organ Mapping**: GTEx v8 bulk RNA-sequencing data. Available via the GTEx Portal (https://www.gtexportal.org/).

## Citation
If you use this code or our findings in your research, please cite:
