# interpretability_full_data_shap.py
# Purpose:
# 1) Train ONE final XGBoost model on ALL data using hyperparameters chosen by nested CV
# 2) Compute SHAP values and feature importances on that full-data model
# 3) (Optional) Robustness check: compare full-data SHAP importances to a few fold-models

import os
import numpy as np
import pandas as pd
import joblib
import shap
import matplotlib.pyplot as plt

from xgboost import XGBRegressor
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from scipy.stats import spearmanr, kendalltau

# -------------------------
# 0) Config
# -------------------------
DATA_FILE = "Detectron_variants_ON_OFF_ratio_Data_for_analysis.xlsx"

# Your 7-feature set (edit if needed)
FEATURES = [
    "bulge_length", "loop_length", "d_length",
    "stem1_stem2_length", "stem1_length", "stem2_length",
    "deltaG_hairpin"
]

TARGET_CANDIDATES = [
    "Average_ON_OFF",          # preferred if present
    "ON_OFF_ratio"             # fallback
]

# <<< REPLACE with the best hyperparameters you selected via nested CV >>>
BEST_PARAMS = {
    "n_estimators": 200,
    "max_depth": 6,
    "learning_rate": 0.1,
    "subsample": 0.8,
    "colsample_bytree": 1.0,
    "reg_alpha": 0.0,
    "reg_lambda": 1.0,
    "random_state": 42,
    "objective": "reg:squarederror",
}

# Robustness settings
DO_ROBUSTNESS = True       # set False to skip
ROBUSTNESS_FOLDS = 2       # small number (2–3) is enough for a supplement panel
RANDOM_STATE = 42

# -------------------------
# 1) Load data & set target
# -------------------------
df = pd.read_excel(DATA_FILE)
print("✅ Loaded data. Columns:", df.columns.tolist())

# Pick target
y = None
for c in TARGET_CANDIDATES:
    if c in df.columns:
        y = df[c].values
        print(f"✅ Using target column: {c}")
        break

if y is None:
    # If neither target exists, compute Average_ON_OFF from replicates (edit names if yours differ)
    repl_cols = [
        "normalized_Replicate_1_ON/OFF",
        "normalized_Replicate_2_ON/OFF",
        "normalized_Replicate_3_ON/OFF",
    ]
    if not all(c in df.columns for c in repl_cols):
        raise ValueError("No target found and cannot compute Average_ON_OFF from missing replicate columns.")
    y = df[repl_cols].mean(axis=1).values
    print("ℹ️ Computed Average_ON_OFF from replicate columns.")

# Ensure features exist
missing = [f for f in FEATURES if f not in df.columns]
if missing:
    raise ValueError(f"Missing required feature columns: {missing}")

X = df[FEATURES].copy().values
print(f"✅ Using {len(FEATURES)} features, dataset size: {X.shape[0]} rows")

# -------------------------
# 2) Fit FINAL model on ALL data (for interpretability)
# -------------------------
scaler = StandardScaler()
X_scaled = scaler.fit_transform(X)

final_model = XGBRegressor(**BEST_PARAMS)
final_model.fit(X_scaled, y)
joblib.dump(final_model, "final_xgb_full_data.pkl")
joblib.dump(scaler, "final_scaler_full_data.pkl")
print("✅ Trained final model on ALL data and saved to final_xgb_full_data.pkl")

# -------------------------
# 3) SHAP on the full-data model
# -------------------------
print("🔹 Computing SHAP values on FULL DATA (this is the main interpretability analysis)...")
explainer = shap.Explainer(final_model, X_scaled)
shap_values = explainer(X_scaled)  # shap.Explanation
SV = shap_values.values            # (n_samples, n_features)

# Feature importance from mean |SHAP|
mean_abs_shap = np.abs(SV).mean(axis=0)
feat_imp_df = pd.DataFrame({
    "Feature": FEATURES,
    "MeanAbsSHAP": mean_abs_shap
}).sort_values("MeanAbsSHAP", ascending=False)

feat_imp_df.to_excel("Final_SHAP_Feature_Importance.xlsx", index=False)
print("✅ Saved Final_SHAP_Feature_Importance.xlsx")

# Save full SHAP table (includes SHAP per feature + original & scaled features + prediction)
pred_full = final_model.predict(X_scaled)

shap_cols = {f"SHAP_{f}": SV[:, i] for i, f in enumerate(FEATURES)}
full_shap_df = pd.concat([
    pd.DataFrame(shap_cols),
    pd.DataFrame(X, columns=[f"RAW_{f}" for f in FEATURES]),
    pd.DataFrame(X_scaled, columns=[f"SCALED_{f}" for f in FEATURES]),
    pd.DataFrame({"Predicted": pred_full, "Target": y})
], axis=1)

full_shap_df.to_excel("Final_SHAP_Values_AllData.xlsx", index=False)
print("✅ Saved Final_SHAP_Values_AllData.xlsx")

# -------------------------
# 4) Per-feature SHAP vs Feature plots + formatted Excel
# -------------------------
os.makedirs("plots_shap_vs_feature", exist_ok=True)
os.makedirs("excel_shap_vs_feature", exist_ok=True)

for i, f in enumerate(FEATURES):
    # Plot
    plt.figure(figsize=(7, 5))
    plt.scatter(X[:, i], SV[:, i], alpha=0.5)
    plt.xlabel(f)
    plt.ylabel(f"SHAP value ({f})")
    plt.title(f"SHAP vs {f} (final full-data model)")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join("plots_shap_vs_feature", f"SHAP_vs_{f}_AllData.png"), dpi=300)
    plt.close()

    # Formatted Excel: first row = unique feature values, below = stacked SHAP values
    uniq = np.unique(X[:, i])
    # build stacking dict
    col_dict = {}
    for v in uniq:
        col_dict[v] = SV[X[:, i] == v, i].tolist()

    max_len = max(len(v) for v in col_dict.values()) if len(col_dict) > 0 else 0
    # pad columns to equal length
    stacked = {str(k): vals + [np.nan] * (max_len - len(vals)) for k, vals in col_dict.items()}
    df_stacked = pd.DataFrame(stacked)
    # Insert the header row with the feature values
    header = pd.DataFrame([list(df_stacked.columns)])
    df_out = pd.concat([header, df_stacked], ignore_index=True)
    df_out.to_excel(os.path.join("excel_shap_vs_feature", f"SHAP_vs_{f}_AllData_Formatted.xlsx"),
                    index=False, header=False)

print("✅ Saved SHAP vs Feature plots and formatted Excel files.")

# -------------------------
# 5) (Optional) Robustness check:
#    Compare full-data SHAP importances to a few fold-models
# -------------------------
if DO_ROBUSTNESS:
    print("🔹 Running SHAP robustness check on a few folds...")
    kf = KFold(n_splits=ROBUSTNESS_FOLDS, shuffle=True, random_state=RANDOM_STATE)

    fold_imps = []
    fold_ids  = []
    for fold, (tr_idx, te_idx) in enumerate(kf.split(X), start=1):
        X_tr, y_tr = X[tr_idx], y[tr_idx]

        sc = StandardScaler()
        X_trs = sc.fit_transform(X_tr)

        fold_model = XGBRegressor(**BEST_PARAMS)
        fold_model.fit(X_trs, y_tr)

        fold_explainer = shap.Explainer(fold_model, X_trs)
        fold_sv = fold_explainer(X_trs).values
        fold_imp = np.abs(fold_sv).mean(axis=0)  # mean |SHAP| per feature
        fold_imps.append(fold_imp)
        fold_ids.append(f"Fold{fold}")

    fold_imp_df = pd.DataFrame(fold_imps, columns=FEATURES, index=fold_ids)
    fold_imp_df.to_excel("SHAP_Fold_Importance.xlsx")
    print("✅ Saved SHAP_Fold_Importance.xlsx")

    # Compare rank order to full-data SHAP importance
    full_rank = pd.Series(mean_abs_shap, index=FEATURES).rank(method="average")
    rows = []
    for ridx, row in fold_imp_df.iterrows():
        fold_rank = row.rank(method="average")
        sp, sp_p = spearmanr(full_rank.values, fold_rank.values)
        kt, kt_p = kendalltau(full_rank.values, fold_rank.values)
        rows.append({
            "Fold": ridx,
            "Spearman_r": sp, "Spearman_p": sp_p,
            "Kendall_tau": kt, "Kendall_p": kt_p
        })
    robust_df = pd.DataFrame(rows)
    robust_df.to_excel("SHAP_Robustness_Correlation.xlsx", index=False)
    print("✅ Saved SHAP_Robustness_Correlation.xlsx")

print("\n🎉 Done. Main interpretability = full-data SHAP. Robustness = fold SHAP correlations.\n"
      "Files written:\n"
      " - Final_SHAP_Feature_Importance.xlsx\n"
      " - Final_SHAP_Values_AllData.xlsx\n"
      " - plots_shap_vs_feature/SHAP_vs_<feature>_AllData.png\n"
      " - excel_shap_vs_feature/SHAP_vs_<feature>_AllData_Formatted.xlsx\n"
      " - (optional) SHAP_Fold_Importance.xlsx\n"
      " - (optional) SHAP_Robustness_Correlation.xlsx\n")
