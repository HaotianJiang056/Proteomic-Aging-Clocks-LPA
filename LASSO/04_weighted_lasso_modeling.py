"""
Step 4: Weighted LASSO and AgeGap Calculation
Purpose: Train the final aging clocks using penalty factors and calculate AgeGaps.
"""

import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.linear_model import LassoCV, Lasso
from sklearn.preprocessing import StandardScaler

# --- Penalty Logic ---
# Significant proteins (low q-values) receive lower penalty weights, 
# making them more likely to be retained in the sparse model.
W_MIN = 1e-6 
W_MAX = 1.0

def calculate_age_gap(df_results):
    """
    Computes AgeGap: Predicted Age - OLS_expected(Chronological Age).
    Standardizes the result within organ (Z-score).
    """
    X = sm.add_constant(df_results['age'])
    ols_model = sm.OLS(df_results['pred_age'], X).fit()
    df_results['fitted_age'] = ols_model.predict(X)
    df_results['age_gap_raw'] = df_results['pred_age'] - df_results['fitted_age']
    
    # Z-scoring the residuals
    df_results['age_gap'] = (df_results['age_gap_raw'] - df_results['age_gap_raw'].mean()) / df_results['age_gap_raw'].std()
    return df_results

def train_weighted_lasso(X_train_std, y_train, q_values):
    """
    Fits LASSO with feature-specific penalty factors.
    X_penalty = X_std / weights
    """
    # map q-values to weights
    weights = np.clip(q_values, W_MIN, W_MAX)
    X_train_pf = X_train_std / weights
    
    model = LassoCV(cv=5, max_iter=5000, random_state=0)
    model.fit(X_train_pf, y_train)
    
    # Final Lasso with chosen alpha
    final_lasso = Lasso(alpha=model.alpha_)
    final_lasso.fit(X_train_pf, y_train)
    
    # Rescale coefficients back to the original scale
    coef_original_scale = final_lasso.coef_ / weights
    return final_lasso, coef_original_scale

# --- Execution ---
# 1. Load LPA-augmented protein panels
# 2. Apply weights to proteins from Step 3
# 3. Train model and predict across all samples
# 4. Calculate AgeGap and save results