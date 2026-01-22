## LASSO Aging-Clock Construction

We employ a two-stage penalized linear regression framework to build organ-specific aging clocks. This approach prioritizes proteins with high statistical confidence while allowing the model to discover new aging markers from the LPA-augmented panels.

### 1. Significance-Based Weighting
- **Baseline Feature Set**: We utilize the organ-enriched protein lists provided by **Oh et al. (2025)** as a primary reference.
- **Inference**: Using `03_debiased_lasso_inference.py`, we perform debiased LASSO inference on the UK Biobank test set to calculate $q$-values (FDR-BH corrected p-values) for these proteins.
- **Penalty Factors**: These $q$-values are used as penalty factors in the final model. Proteins with high significance ($low \ q$) are assigned smaller penalty weights, preferentially retaining them during feature selection.

### 2. Final Clock Training
- **Algorithm**: Weighted LASSO (L1-regularized linear regression).
- **Optimization**: The regularization parameter ($\lambda$) is chosen via 5-fold cross-validation, targeting a performance cutoff of 0.95 relative to the maximum $R^2$.
- **AgeGap Definition**: The AgeGap is defined as the standardized residual from an Ordinary Least Squares (OLS) regression of predicted age on chronological age. This ensures the AgeGap is uncorrelated with chronological age.

$$AgeGap = \frac{\Delta_{age} - \mu_{\Delta}}{\sigma_{\Delta}}$$
where $\Delta_{age} = Age_{pred} - (a \cdot Age_{chron} + b)$.

### Requirements
- Python (>= 3.8)
- Libraries: `scikit-learn`, `statsmodels`, `pandas`, `numpy`, `scipy`
