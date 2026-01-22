## LightGBM Nonlinear Modeling

While LASSO provides a sparse linear baseline, we use **LightGBM** to capture potential nonlinear aging trajectories. To prevent overfitting in high-dimensional proteomic data, we implement a hybrid feature selection strategy.

### 1. Hybrid Feature Selection
- **LPA-Derived Proteins**: For new proteins identified by the Latent Profile Analysis (LPA), we apply the **Boruta** algorithm (via `shaphypetune`). This ensures only "all-relevant" features are passed to the nonlinear model.
- **Validated Proteins**: Non-zero weight proteins from **Oh et al. (2025)** are considered gold-standard markers. These are automatically included in the final feature set without additional Boruta screening.
- **Final Set**: The union of Boruta-selected LPA proteins and Oh et al. validated proteins forms the input for the LightGBM regressor.

### 2. Hyperparameter Optimization
We utilize **Optuna** to perform Bayesian optimization of LightGBM hyperparameters (e.g., `learning_rate`, `num_leaves`, `max_depth`). The optimization objective is the minimization of the Root Mean Square Error (RMSE) across 5-fold cross-validation on the training centers.

### 3. AgeGap and Standardization
Similar to the LASSO pipeline, the LightGBM AgeGap is calculated by removing the linear trend between predicted age and chronological age using OLS residuals.
- **Center-Level Split**: Models are trained on 11 UK Biobank centers and validated on 11 independent centers to ensure geographic and process-level robustness.
- **Output**: Each organ generates a model file (`.pkl`) and a prediction file containing chronological age, predicted age, and the standardized AgeGap.

### Requirements
- Python (>= 3.8)
- Libraries: `lightgbm`, `optuna`, `shaphypetune`, `scikit-learn`, `statsmodels`
