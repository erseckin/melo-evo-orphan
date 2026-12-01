import os
import sys
import json
import time
import itertools
import numpy as np
import pandas as pd
from joblib import dump, load
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import (roc_auc_score, average_precision_score, f1_score, precision_score,
                             recall_score, matthews_corrcoef, accuracy_score,
                             precision_recall_curve, roc_curve)

FEATURE_TABLE = sys.argv[1]
TASK = sys.argv[2]                      # "orphan" or "denovo"
SEED = 42
OUTER_FOLDS = 5

SETTINGS = {
    "orphan": dict(grid={"max_features": ["sqrt"], "min_samples_leaf": [2, 10]},
                   inner="holdout", tune_trees=200, final_trees=300),
    "denovo": dict(grid={"max_features": ["sqrt", 0.33], "min_samples_leaf": [1, 3, 10, 30]},
                   inner="cv3", tune_trees=300, final_trees=600),
}

NOT_FEATURES = ["Species", "Orphan_status", "Emergence", "InterPro", "SignalP", "Number_of_homologs",
                "Orthogroup", "Root", "Transcription", "Proteomics", "Riboseq"]

PREFIX = f"final_{TASK}"
CKPT = f"{PREFIX}_checkpoints"
os.makedirs(CKPT, exist_ok=True)

# ---------------------------------------------------------------- data
df = pd.read_csv(FEATURE_TABLE, sep="\t", low_memory=False)
if TASK == "orphan":
    df = df[((df["Orphan_status"] == 1) & df["Orthogroup"].notna()) | (df["Orphan_status"] == 0)].copy()
    y = df["Orphan_status"].astype(int).values
    pos_name = "orphan"
elif TASK == "denovo":
    df = df[(df["Orphan_status"] == 1) & df["Emergence"].isin(["diverged", "denovo"])].copy()
    y = df["Emergence"].map({"denovo": 1, "diverged": 0}).astype(int).values
    pos_name = "de novo"
else:
    sys.exit("TASK must be 'orphan' or 'denovo'")

groups = np.where(df["Orthogroup"].notna(), df["Orthogroup"].astype(str),
                  "noOG_" + df["Sequence_id"].astype(str))
root = df["Root"].fillna("NA").astype(str).values if "Root" in df.columns else np.full(len(df), "NA")
X = df.drop(columns=[c for c in NOT_FEATURES if c in df.columns]).set_index("Sequence_id")
non_numeric = X.select_dtypes(exclude="number").columns.tolist()
assert not non_numeric, f"Non-numeric feature columns left: {non_numeric}"

CFG = SETTINGS[TASK]
GRID_SPEC = CFG["grid"]
TUNE_N_ESTIMATORS, FINAL_N_ESTIMATORS = CFG["tune_trees"], CFG["final_trees"]
grid = [dict(zip(GRID_SPEC, v)) for v in itertools.product(*GRID_SPEC.values())]
print(f"Inner selection: {CFG['inner']} | trees: {TUNE_N_ESTIMATORS} (tuning), "
      f"{FINAL_N_ESTIMATORS} (evaluation/final)")
print(f"Task: {TASK} | {len(y)} seqs ({y.mean():.1%} {pos_name}) | {len(set(groups))} groups | "
      f"{X.shape[1]} features")
print(f"Features: {', '.join(X.columns)}")
print(f"Grid ({len(grid)} settings): {grid}\n")


def make_rf(params, n_estimators):
    return RandomForestClassifier(n_estimators=n_estimators, **params, class_weight="balanced",
                                  n_jobs=-1, random_state=SEED)


def f1_best_threshold(yt, p):
    prec, rec, thr = precision_recall_curve(yt, p)
    f1 = 2 * prec[:-1] * rec[:-1] / np.clip(prec[:-1] + rec[:-1], 1e-12, None)
    return float(thr[np.argmax(f1)])


def scores(yt, p, thr):
    pred = (p >= thr).astype(int) if thr != 0.5 else (p > 0.5).astype(int)
    return {"F1": f1_score(yt, pred), "Precision": precision_score(yt, pred, zero_division=0),
            "Recall": recall_score(yt, pred), "MCC": matthews_corrcoef(yt, pred),
            "Accuracy": accuracy_score(yt, pred)}


def inner_selection(Xtr, ytr, gtr, label):
    """Grouped inner selection: pick params by ROC-AUC, then the threshold from the same
    held-out probabilities. 'cv3' = 3 grouped folds; 'holdout' = first fold of a grouped 5-fold
    split (20% of the training orthogroups held out once)."""
    if CFG["inner"] == "cv3":
        inner = list(StratifiedGroupKFold(3, shuffle=True, random_state=SEED).split(Xtr, ytr, gtr))
    else:
        inner = [next(StratifiedGroupKFold(5, shuffle=True, random_state=SEED).split(Xtr, ytr, gtr))]
    held = np.concatenate([iva for _, iva in inner])          # indices with a held-out prediction
    preds = {i: np.full(len(ytr), np.nan) for i in range(len(grid))}
    for i, params in enumerate(grid):
        t0 = time.time()
        for itr, iva in inner:
            m = make_rf(params, TUNE_N_ESTIMATORS).fit(Xtr.iloc[itr], ytr[itr])
            preds[i][iva] = m.predict_proba(Xtr.iloc[iva])[:, 1]
        print(f"    [{label}] {params}: inner AUC {roc_auc_score(ytr[held], preds[i][held]):.4f}  "
              f"PR-AUC {average_precision_score(ytr[held], preds[i][held]):.4f}  ({time.time() - t0:.0f}s)")
    aucs = [roc_auc_score(ytr[held], preds[i][held]) for i in range(len(grid))]
    best = int(np.argmax(aucs))
    return grid[best], f1_best_threshold(ytr[held], preds[best][held]), aucs[best]


# ---------------------------------------------------------------- nested CV
outer = list(StratifiedGroupKFold(OUTER_FOLDS, shuffle=True, random_state=SEED).split(X, y, groups))
oof_proba = np.full(len(y), np.nan)
rows, fold_importances = [], []
t_start = time.time()

for fold, (tr, te) in enumerate(outer, 1):
    assert not set(groups[tr]) & set(groups[te])
    ck = os.path.join(CKPT, f"fold{fold}.joblib")
    if os.path.exists(ck):
        res = load(ck)
        print(f"Outer fold {fold}: loaded from checkpoint")
    else:
        t0 = time.time()
        print(f"Outer fold {fold}: tuning on {len(tr)} seqs")
        params, thr, inner_auc = inner_selection(X.iloc[tr], y[tr], groups[tr], f"fold {fold}")
        m = make_rf(params, FINAL_N_ESTIMATORS).fit(X.iloc[tr], y[tr])
        res = {"te": te, "proba": m.predict_proba(X.iloc[te])[:, 1], "params": params,
               "threshold": thr, "inner_auc": inner_auc, "importances": m.feature_importances_}
        dump(res, ck)
        print(f"  -> chosen {params}, threshold {thr:.3f} ({(time.time() - t0) / 60:.1f} min)")
    oof_proba[res["te"]] = res["proba"]
    fold_importances.append(res["importances"])
    yt, p = y[res["te"]], res["proba"]
    base = {"fold": fold, "params": json.dumps(res["params"]), "ROC_AUC": roc_auc_score(yt, p),
            "PR_AUC": average_precision_score(yt, p)}
    rows.append({**base, "threshold_type": "default_0.5", "threshold": 0.5, **scores(yt, p, 0.5)})
    rows.append({**base, "threshold_type": "tuned_inner", "threshold": res["threshold"],
                 **scores(yt, p, res["threshold"])})
    done = fold
    eta = (time.time() - t_start) / 60 / max(1, done) * (OUTER_FOLDS + 1 - done)
    print(f"  fold {fold}: AUC {base['ROC_AUC']:.3f}  PR-AUC {base['PR_AUC']:.3f}  "
          f"F1@0.5 {rows[-2]['F1']:.3f}  F1@tuned {rows[-1]['F1']:.3f}  "
          f"MCC@0.5 {rows[-2]['MCC']:.3f}  MCC@tuned {rows[-1]['MCC']:.3f}   (rough ETA {eta:.0f} min)\n")

folds = pd.DataFrame(rows)
folds.to_csv(f"{PREFIX}_outer_folds.tsv", sep="\t", index=False)
cols = ["ROC_AUC", "PR_AUC", "F1", "Precision", "Recall", "MCC", "Accuracy", "threshold"]
g = folds.groupby("threshold_type")[cols]
summary = g.mean().round(3).astype(str) + " ± " + g.std().round(3).astype(str)
summary.to_csv(f"{PREFIX}_summary.tsv", sep="\t")
print(f"Nested grouped CV, {OUTER_FOLDS} outer folds (mean ± sd); "
      f"PR-AUC baseline = {y.mean():.3f}")
print(summary.T.to_string())

pd.DataFrame({"Sequence_id": X.index, "Orthogroup": groups, "Root": root, "true": y,
              "proba_outer_oof": oof_proba}).to_csv(f"{PREFIX}_outer_oof_predictions.tsv",
                                                    sep="\t", index=False)

# ---------------------------------------------------------------- final model on all data
print("\nFinal model: inner selection on all labelled data")
final_params, final_thr, final_auc = inner_selection(X, y, groups, "final")
final = make_rf(final_params, FINAL_N_ESTIMATORS).fit(X, y)
dump({"model": final, "threshold": final_thr, "params": final_params, "features": list(X.columns)},
     f"{PREFIX}_model.joblib")
with open(f"{PREFIX}_params.json", "w") as f:
    json.dump({"task": TASK, "params": final_params, "n_estimators": FINAL_N_ESTIMATORS,
               "threshold_f1_opt": final_thr, "inner_grouped_cv_auc": final_auc,
               "features": list(X.columns), "grid": GRID_SPEC, "inner_selection": CFG["inner"]},
              f, indent=2)
print(f"  chosen {final_params}, threshold {final_thr:.3f}, grouped CV AUC {final_auc:.4f}")

# ---------------------------------------------------------------- Gini importances
fi = np.array(fold_importances)
imp = pd.DataFrame({"feature": X.columns, "gini_importance_final": final.feature_importances_,
                    "outer_fold_mean": fi.mean(0), "outer_fold_sd": fi.std(0, ddof=1)}
                   ).sort_values("gini_importance_final", ascending=False)
imp.insert(0, "rank", range(1, len(imp) + 1))
imp.to_csv(f"{PREFIX}_gini_importance.tsv", sep="\t", index=False)
print("\nTop 15 features (Gini importance, final model):")
print(imp.head(15).round(4).to_string(index=False))

# ---------------------------------------------------------------- figures
title = "Orphan vs non-orphan" if TASK == "orphan" else "De novo vs highly diverged"
fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.2))
pr, rc, _ = precision_recall_curve(y, oof_proba)
fpr, tpr, _ = roc_curve(y, oof_proba)
axes[0].plot(rc, pr, lw=2, color="#2a78d6",
             label=f"Split by orthogroup (AP = {average_precision_score(y, oof_proba):.2f})")
axes[0].axhline(y.mean(), color="#8a8984", lw=1, ls=(0, (1, 3)), label=f"Baseline ({y.mean():.2f})")
axes[1].plot(fpr, tpr, lw=2, color="#2a78d6",
             label=f"Split by orthogroup (AUC = {roc_auc_score(y, oof_proba):.2f})")
axes[1].plot([0, 1], [0, 1], color="#8a8984", lw=1, ls=(0, (1, 3)))
axes[0].set(xlabel="Recall", ylabel="Precision", title="Precision-recall", xlim=(0, 1), ylim=(0, 1.02))
axes[1].set(xlabel="False positive rate", ylabel="True positive rate", title="ROC", xlim=(0, 1), ylim=(0, 1.02))
for ax in axes:
    ax.legend(fontsize=7, frameon=False, loc="lower left" if ax is axes[0] else "lower right")
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    ax.grid(color="#e6e5e1", lw=0.8)
    ax.set_axisbelow(True)
fig.suptitle(f"{title}: outer out-of-fold predictions, nested grouped CV", fontsize=10, x=0.02, ha="left")
fig.tight_layout()
fig.savefig(f"{PREFIX}_pr_roc_curves.png", dpi=300)
plt.close(fig)

top = imp.head(20).iloc[::-1]
fig, ax = plt.subplots(figsize=(6.5, 6.8))
ax.barh(top["feature"], top["gini_importance_final"], height=0.6, color="#2a78d6",
        xerr=top["outer_fold_sd"], error_kw=dict(ecolor="#52514e", elinewidth=1, capsize=2))
ax.set_xlabel("Gini importance (mean decrease in impurity)")
ax.set_title(f"{title}: top 20 features", fontsize=10, loc="left")
ax.tick_params(colors="#52514e", labelsize=8)
for s in ["top", "right"]:
    ax.spines[s].set_visible(False)
ax.xaxis.grid(True, color="#e6e5e1", lw=0.8)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(f"{PREFIX}_gini_importance_top20.png", dpi=300)
plt.close(fig)

print(f"\nTotal time: {(time.time() - t_start) / 60:.0f} min")
print(f"Saved: {PREFIX}_summary.tsv, {PREFIX}_outer_folds.tsv, {PREFIX}_outer_oof_predictions.tsv, "
      f"{PREFIX}_model.joblib, {PREFIX}_params.json, {PREFIX}_gini_importance.tsv, "
      f"{PREFIX}_pr_roc_curves.png, {PREFIX}_gini_importance_top20.png")
