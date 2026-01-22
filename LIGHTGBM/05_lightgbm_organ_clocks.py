"""
Step 5: LightGBM Aging Clock Pipeline
Purpose: 
    1. Hybrid Feature Selection: Boruta on LPA proteins + Fixed Oh et al. (2025) proteins.
    2. Hyperparameter optimization via Optuna.
    3. Nonlinear age prediction and AgeGap calculation.
"""

import os
import json
import pickle
import numpy as np
import pandas as pd
import lightgbm as lgb
import optuna
import statsmodels.api as sm
from scipy.stats import pearsonr, zscore
from shaphypetune import BoostBoruta
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LinearRegression

# --- Configuration ---
INPUT_PROTEIN_DATA = "data/npx_data.csv"
INPUT_METADATA = "data/sample_metadata_with_splits.csv" # Includes 'split' (center-based)
INPUT_LPA_LISTS = "data/lpa_enriched_genes.xlsx"
INPUT_OH_ET_AL_LISTS = "data/oh_et_al_validated_genes.xlsx" # From Oh et al. (2025)
OUTPUT_DIR = "results/lightgbm_models"

N_TRIALS = 100  # Optuna optimization rounds
RANDOM_STATE = 42

os.makedirs(OUTPUT_DIR, exist_ok=True)

def calculate_age_gap(df):
    """Consistent AgeGap calculation via OLS residuals."""
    X = sm.add_constant(df['age'])
    ols = sm.OLS(df['pred_age'], X).fit()
    df['fitted_age'] = ols.predict(X)
    df['age_gap'] = zscore(df['pred_age'] - df['fitted_age'])
    return df

def run_organ_pipeline(organ_name, lpa_proteins, oh_proteins, df_train, df_test):
    print(f"\n>>> Processing Organ: {organ_name}")
    
    # 1. Feature Selection Logic
    # Identify which proteins are from LPA (to be screened) and Oh et al (to be kept)
    X_train_lpa = df_train[lpa_proteins]
    y_train = df_train['age']
    
    # Run Boruta ONLY on LPA-derived proteins
    print(f"Running Boruta on {len(lpa_proteins)} LPA-derived proteins...")
    base_model = lgb.LGBMRegressor(n_estimators=50, random_state=RANDOM_STATE, verbosity=-1)
    boruta = BoostBoruta(
        estimator=base_model,
        max_iter=100,
        importance_type='shap_importances',
        verbose=0
    )
    boruta.fit(X_train_lpa.values, y_train.values)
    
    selected_lpa = list(X_train_lpa.columns[boruta.support_])
    # Combine Boruta-selected LPA proteins with the fixed Oh et al. proteins
    final_features = list(set(selected_lpa + oh_proteins))
    print(f"Final feature count: {len(final_features)} ({len(selected_lpa)} LPA + {len(oh_proteins)} Oh et al.)")

    # 2. Hyperparameter Optimization via Optuna
    X_train = df_train[final_features]
    X_test = df_test[final_features]
    y_test = df_test['age']

    def objective(trial):
        params = {
            'num_leaves': trial.suggest_int('num_leaves', 2, 64),
            'learning_rate': trial.suggest_float('learning_rate', 0.001, 0.1, log=True),
            'max_depth': trial.suggest_int('max_depth', 3, 12),
            'min_child_samples': trial.suggest_int('min_child_samples', 20, 500),
            'feature_fraction': trial.suggest_float('feature_fraction', 0.5, 1.0),
            'bagging_fraction': trial.suggest_float('bagging_fraction', 0.5, 1.0),
            'bagging_freq': trial.suggest_int('bagging_freq', 1, 7),
            'verbosity': -1
        }
        # Use cross-validation on the training set
        dtrain = lgb.Dataset(X_train, label=y_train)
        cv_results = lgb.cv(params, dtrain, nfold=5, metrics='rmse', seed=RANDOM_STATE)
        return cv_results['rmse-mean'][-1]

    study = optuna.create_study(direction='minimize')
    study.optimize(objective, n_trials=N_TRIALS)

    # 3. Final Training & Prediction
    best_model = lgb.LGBMRegressor(**study.best_params, n_estimators=100, random_state=RANDOM_STATE)
    best_model.fit(X_train, y_train)
    
    # Save Model
    with open(os.path.join(OUTPUT_DIR, f"{organ_name}_lgb_model.pkl"), 'wb') as f:
        pickle.dump(best_model, f)

    # Predictions
    df_train_res = df_train[['eid', 'age']].copy()
    df_test_res = df_test[['eid', 'age']].copy()
    
    df_train_res['pred_age'] = best_model.predict(X_train)
    df_test_res['pred_age'] = best_model.predict(X_test)
    
    # 4. Calculate AgeGap (Standardized)
    full_results = pd.concat([df_train_res, df_test_res])
    full_results = calculate_age_gap(full_results)
    
    # Save Results
    full_results.to_csv(os.path.join(OUTPUT_DIR, f"{organ_name}_predictions.csv"), index=False)
    print(f"Organ {organ_name} completed. Test R2: {best_model.score(X_test, y_test):.4f}")

# --- Main Logic ---
# [Standard data loading and center-split application here]
# ...