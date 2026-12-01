import sys
import numpy as np
import pandas as pd
from joblib import load
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split

NOT_FEATURES = ["Species", "Orphan_status", "Emergence", "InterPro", "SignalP", "Number_of_homologs",
                "Orthogroup", "Root", "Transcription", "Proteomics", "Riboseq"]
ORIGINAL_PARAMS = dict(n_estimators=600, max_features=None, min_samples_leaf=1, min_samples_split=2,
                       max_depth=None, class_weight="balanced", n_jobs=-1, random_state=42)


def retrain_original(df):
    d = df[(df["Orphan_status"] == 1) & df["Emergence"].isin(["diverged", "denovo"])]
    X = d.drop(columns=[c for c in NOT_FEATURES if c in d.columns]).set_index("Sequence_id")
    y = d["Emergence"].map({"denovo": 1, "diverged": 0}).values
    X80, _, y80, _ = train_test_split(X, y, test_size=0.20, stratify=y, random_state=42)
    print(f"Retraining original-setup model without Riboseq on {len(y80)} sequences "
          f"({X.shape[1]} features)...")
    return RandomForestClassifier(**ORIGINAL_PARAMS).fit(X80, y80)

feature_file, old_model_file, new_model_file = sys.argv[1:4]
HIGH, LOW = 0.8, 0.2
CLADE_MAP = {"clade1": "Clade I", "clade1_wo_ment": "Clade I", "clade2": "Clade II",
             "clade3": "Clade III + all Meloidogyne", "all_melo": "Clade III + all Meloidogyne"}

df = pd.read_csv(feature_file, sep="\t", low_memory=False)
unc = df[(df["Orphan_status"] == 1) & ~df["Emergence"].isin(["denovo", "diverged"])].copy()
unc["Root"] = unc["Root"].fillna("NA").astype(str)
unc["Clade"] = unc["Root"].map(CLADE_MAP).fillna("Root " + unc["Root"])
print(f"Unclassified orphans: {len(unc)}")
print(unc["Clade"].value_counts().to_string(), "\n")

probas = {}
for name, path in [("old", old_model_file), ("new", new_model_file)]:
    if path == "retrain_original":
        model = retrain_original(df)
    else:
        obj = load(path)
        model = obj["model"] if isinstance(obj, dict) else obj
    feats = list(model.feature_names_in_)            # exactly the columns the model was trained on
    if "Riboseq" in feats:
        sys.exit(f"The {name} model ({path}) uses the Riboseq column. "
                 f"Use 'retrain_original' instead of the file to rebuild it without Riboseq.")
    missing = [f for f in feats if f not in unc.columns]
    assert not missing, f"{name} model needs columns missing from the table: {missing}"
    probas[name] = model.predict_proba(unc[feats])[:, 1]
    print(f"{name} model: {type(model).__name__}, {len(feats)} features")

unc["proba_old"], unc["proba_new"] = probas["old"], probas["new"]
unc["denovo_old"] = (unc["proba_old"] > 0.5).astype(int)
unc["denovo_new"] = (unc["proba_new"] > 0.5).astype(int)
unc[["Sequence_id", "Species", "Orthogroup", "Root", "Clade", "proba_old", "proba_new",
     "denovo_old", "denovo_new"]].to_csv("unclassified_predictions_old_vs_new.tsv", sep="\t", index=False)


def summarise(g):
    out = {"n": len(g)}
    for m in ["old", "new"]:
        p = g[f"proba_{m}"]
        out[f"{m}_n_denovo"] = int((p > 0.5).sum())
        out[f"{m}_%_denovo"] = round(100 * (p > 0.5).mean(), 1)
        out[f"{m}_mean_proba"] = round(p.mean(), 3)
        out[f"{m}_%_high_conf_denovo"] = round(100 * (p >= HIGH).mean(), 1)
        out[f"{m}_%_high_conf_diverged"] = round(100 * (p <= LOW).mean(), 1)
    out["%_same_call"] = round(100 * (g["denovo_old"] == g["denovo_new"]).mean(), 1)
    out["n_old_denovo_to_new_diverged"] = int(((g["denovo_old"] == 1) & (g["denovo_new"] == 0)).sum())
    out["n_old_diverged_to_new_denovo"] = int(((g["denovo_old"] == 0) & (g["denovo_new"] == 1)).sum())
    out["corr_proba"] = round(np.corrcoef(g["proba_old"], g["proba_new"])[0, 1], 3) if len(g) > 2 else np.nan
    return pd.Series(out)


res = pd.concat([unc.groupby("Clade").apply(summarise),
                 summarise(unc).to_frame("ALL").T])
res.to_csv("unclassified_old_vs_new_by_clade.tsv", sep="\t")
pd.set_option("display.width", 200)
print("\nPredicted de novo among unclassified orphans, old vs new model:")
print(res.T.to_string())
print("\nSaved: unclassified_old_vs_new_by_clade.tsv, unclassified_predictions_old_vs_new.tsv")
