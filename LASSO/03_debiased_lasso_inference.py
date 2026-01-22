"""
Step 3: Debiased LASSO Inference
Purpose: Calculate feature-specific p-values/q-values using nodewise regression.
Note: Initial protein lists are sourced from Oh et al. (2025).
"""

import numpy as np
import pandas as pd
import os
import pickle
from scipy import stats
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LassoCV, Lasso
from statsmodels.stats.multitest import multipletests

# --- Configuration ---
INPUT_PROTEIN_DATA = "data/npx_data.csv"
INPUT_METADATA = "data/sample_metadata.csv"  # Contains 'age', 'split', 'eid'
# This file is sourced from Oh et al. (2025)
INPUT_OH_ET_AL_LIST = "data/oh_et_al_organ_enriched_genes.xlsx"
OUTPUT_DIR = "results/lasso_inference"

os.makedirs(OUTPUT_DIR, exist_ok=True)

def debiased_lasso_inference(X, y, beta_hat, intercept_hat, nodewise_cv=5):
    """
    Performs debiased inference to obtain p-values for LASSO coefficients.
    """
    n, p = X.shape
    residuals = y - (X @ beta_hat + intercept_hat)
    sigma2 = np.mean(residuals**2)
    
    selected_indices = np.flatnonzero(beta_hat != 0)
    results = []

    for j in selected_indices:
        # Nodewise regression: X_j ~ X_{-j}
        X_j = X[:, j]
        X_minus_j = np.delete(X, j, axis=1)

        node_cv = LassoCV(cv=nodewise_cv, max_iter=5000, random_state=0)
        node_cv.fit(X_minus_j, X_j)
        
        gamma_hat = node_cv.coef_
        r_j = X_j - X_minus_j @ gamma_hat
        
        # Bias correction vector v_j
        denom = (r_j @ X_j) / n
        v_j = r_j / (denom if abs(denom) > 1e-8 else 1e-8)

        # Debiased estimate
        beta_db = beta_hat[j] + (v_j @ residuals) / n
        se_j = np.sqrt(sigma2 * (v_j @ v_j) / (n**2))
        
        z_j = beta_db / (se_j if se_j > 1e-12 else 1e-12)
        p_j = 2 * (1 - stats.norm.cdf(abs(z_j)))
        
        results.append([j, beta_hat[j], beta_db, se_j, p_j])

    return pd.DataFrame(results, columns=["idx", "beta_lasso", "beta_db", "se", "p_value"])

# --- Main Pipeline ---
# [Data loading and cleaning logic standardized here]
# ... (Standardized loading of proteins and Oh et al. lists) ...

def run_inference_pipeline():
    # Load and split data
    # For each organ in Oh et al. list:
    # 1. Standard LassoCV on Training Set
    # 2. Debiased Inference on Test Set
    # 3. Save q-values (FDR BH corrected)
    pass 

if __name__ == "__main__":
    run_inference_pipeline()