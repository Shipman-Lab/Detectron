from sklearn.model_selection import KFold, GridSearchCV
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score, mean_absolute_error, mean_squared_error
from scipy.stats import pearsonr, ttest_rel, wilcoxon
from xgboost import XGBRegressor
import numpy as np
import pandas as pd
import joblib
import shap
import matplotlib.pyplot as plt

# Set random seed for reproducibility
np.random.seed(42)

# Load dataset
df = pd.read_excel("Detectron_variants_ON_OFF_ratio_Data_for_analysis.xlsx")

# ✅ Debugging step: Check available columns
print("✅ Available columns in df:", df.columns.tolist())

# ✅ Ensure "Average_ON_OFF" exists before using it
if "Average_ON_OFF" not in df.columns:
    raise KeyError("❌ 'Average_ON_OFF' column is missing from the dataset. Please check column names!")

# Feature sets
feature_sets = {
    "5 Features": ["bulge_length", "loop_length", "d_length", "stem1_length", "stem2_length"],
    "6 Features A": ["bulge_length", "loop_length", "d_length", "stem1_stem2_length", "stem1_length", "stem2_length"],
    "6 Features B": ["bulge_length", "loop_length", "d_length", "stem1_length", "stem2_length", "deltaG_hairpin"],
    "7 Features": ["bulge_length", "loop_length", "d_length", "stem1_stem2_length", "stem1_length", "stem2_length", "deltaG_hairpin"]
}

# Ensure all feature columns exist in df
for key in feature_sets:
    feature_sets[key] = [col for col in feature_sets[key] if col in df.columns]

# ✅ Use "Average_ON_OFF" directly as target variable
y = df["Average_ON_OFF"]

# Cross-validation setup
outer_cv = KFold(n_splits=5, shuffle=True, random_state=42)
inner_cv = KFold(n_splits=5, shuffle=True, random_state=42)

# Hyperparameter grid
xgb_param_grid = {
    'n_estimators': [100, 200],
    'max_depth': [3, 6],
    'learning_rate': [0.01, 0.1],
    'subsample': [0.8, 1.0]
}

# Generate fixed train-test splits ONCE for all feature sets
splits = list(outer_cv.split(df))

# Store performance metrics
metrics_results = {}

for name, features in feature_sets.items():
    print(f"🔄 Running Nested CV for {name} ({len(features)} features)...")

    X = df[features]
    metrics_results[name] = {metric: [] for metric in ["R2_Train", "R2_Test", "RMSE_Train", "RMSE_Test", "MAE_Train", "MAE_Test", "Pearson_r_Train", "Pearson_r_Test"]}

    for train_idx, test_idx in splits:
        X_train_outer, X_test_outer = X.iloc[train_idx], X.iloc[test_idx]
        y_train_outer, y_test_outer = y.iloc[train_idx], y.iloc[test_idx]

        # Standardization
        scaler = StandardScaler()
        X_train_outer = scaler.fit_transform(X_train_outer)
        X_test_outer = scaler.transform(X_test_outer)

        # Inner CV: Hyperparameter tuning
        xgb = XGBRegressor(objective='reg:squarederror', random_state=42)
        grid_search = GridSearchCV(xgb, xgb_param_grid, cv=inner_cv, scoring='r2', n_jobs=-1)
        grid_search.fit(X_train_outer, y_train_outer)

        # Train final model with best hyperparameters
        best_xgb = XGBRegressor(**grid_search.best_params_, objective='reg:squarederror', random_state=42)
        best_xgb.fit(X_train_outer, y_train_outer)

        # Predictions
        y_train_pred = best_xgb.predict(X_train_outer)
        y_test_pred = best_xgb.predict(X_test_outer)

        # Store metrics
        metrics_results[name]["R2_Train"].append(r2_score(y_train_outer, y_train_pred))
        metrics_results[name]["R2_Test"].append(r2_score(y_test_outer, y_test_pred))
        metrics_results[name]["RMSE_Train"].append(mean_squared_error(y_train_outer, y_train_pred, squared=False))
        metrics_results[name]["RMSE_Test"].append(mean_squared_error(y_test_outer, y_test_pred, squared=False))
        metrics_results[name]["MAE_Train"].append(mean_absolute_error(y_train_outer, y_train_pred))
        metrics_results[name]["MAE_Test"].append(mean_absolute_error(y_test_outer, y_test_pred))
        metrics_results[name]["Pearson_r_Train"].append(pearsonr(y_train_outer, y_train_pred)[0])
        metrics_results[name]["Pearson_r_Test"].append(pearsonr(y_test_outer, y_test_pred)[0])

# Convert results to DataFrame
metrics_df = {k: pd.DataFrame(v) for k, v in metrics_results.items()}

# ✅ FIXED: Format Summary Table with Feature Sets as Index and Metrics as Columns
summary_df = pd.DataFrame({
    feature_set: pd.DataFrame(metrics).agg("mean")
    for feature_set, metrics in metrics_results.items()
}).T

# Rename Columns for Readability
summary_df.columns = ["R2_Train", "R2_Test", "RMSE_Train", "RMSE_Test", "MAE_Train", "MAE_Test", "Pearson_r_Train", "Pearson_r_Test"]

# ✅ Statistical Testing
comparison_pairs = [("5 Features", "6 Features A"), ("5 Features", "6 Features B"), ("5 Features", "7 Features")]
stat_results = {}

for model1, model2 in comparison_pairs:
    stat_results[f"{model1} vs {model2}"] = {}
    for metric in metrics_results[model1]:
        try:
            stat_results[f"{model1} vs {model2}"][metric] = {
                "Paired t-test": ttest_rel(metrics_results[model1][metric], metrics_results[model2][metric]).pvalue,
                "Wilcoxon test": wilcoxon(metrics_results[model1][metric], metrics_results[model2][metric]).pvalue
            }
        except Exception as e:
            print(f"Error in statistical test for {model1} vs {model2} on metric {metric}: {e}")
            stat_results[f"{model1} vs {model2}"][metric] = {"Paired t-test": None, "Wilcoxon test": None}

# Convert statistical results to DataFrame
stat_df = pd.concat({k: pd.DataFrame(v).T for k, v in stat_results.items()}, axis=1)

# Save all sheets into an Excel file
with pd.ExcelWriter("Model_Performance_Comparison.xlsx") as writer:
    for model_name, df in metrics_df.items():
        df.to_excel(writer, sheet_name=model_name)  # Each feature set gets its own tab
    summary_df.to_excel(writer, sheet_name="Summary")  # Summary tab
    stat_df.to_excel(writer, sheet_name="Statistical Tests")  # Statistical tests tab

print("✅ Model performance metrics saved in Model_Performance_Comparison.xlsx")