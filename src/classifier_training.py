"""
Step 3 of the LungMAP Metaplasia Pipeline: Classifier Training & Evaluation

Trains classical probes on frozen pathology foundation-model embeddings using
donor-held-out cross-validation. Supports two evaluation units:

  - tile:    each extracted tile is one example
  - polygon: embeddings are aggregated per pathologist annotation polygon

Polygon-level evaluation is the primary readout because pathologist labels are
region-level annotations, not independent per-tile labels.

Usage:
    conda activate lungmap
    python src/classifier_training.py --embeds-dir embeddings_10x_raw --level both
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    classification_report,
    confusion_matrix,
    f1_score,
    roc_auc_score,
)
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import LabelEncoder, StandardScaler


# ──────────────────────────────────────────────
# Configuration
# ──────────────────────────────────────────────

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_EMBEDS_DIR = PROJECT_ROOT / "embeddings_10x_raw"
DEFAULT_RESULTS_DIR = PROJECT_ROOT / "results_10x_raw"

MODELS = [
    "CONCH",
    "UNI2-h",
    "Virchow2",
    "OpenMidnight",
    "CONCHv1_5",
    "GigaPath",
    "H-optimus-1",
]


# ──────────────────────────────────────────────
# Helpers
# ──────────────────────────────────────────────

def resolve_project_path(path_arg: str | Path) -> Path:
    """Resolve CLI paths relative to the project root unless absolute."""
    path = Path(path_arg)
    if path.is_absolute():
        return path
    return PROJECT_ROOT / path


def build_polygon_id(df: pd.DataFrame) -> pd.Series:
    """Return a stable region identifier for pathologist annotation polygons."""
    if "polygon_id" in df.columns:
        return df["polygon_id"].astype(str)

    required = ["tma", "donor", "annotation_file"]
    missing = [col for col in required if col not in df.columns]
    if missing:
        raise ValueError(
            "Cannot build polygon_id. Missing metadata columns: "
            + ", ".join(missing)
        )

    return (
        "TMA" + df["tma"].astype(str)
        + "_" + df["donor"].astype(str)
        + "_" + df["annotation_file"].astype(str)
    )


def aggregate_to_polygons(X: np.ndarray, df: pd.DataFrame) -> tuple[np.ndarray, pd.DataFrame]:
    """
    Aggregate tile embeddings to one feature vector per annotation polygon.

    Features are mean, max, and standard deviation of tile embeddings, plus a
    log tile count scalar. This keeps region-level signal while retaining a
    simple CPU-friendly classifier.
    """
    work = df.copy()
    work["polygon_id"] = build_polygon_id(work)

    features = []
    rows = []

    for polygon_id, idx in work.groupby("polygon_id").groups.items():
        idx = np.fromiter(idx, dtype=int)
        X_poly = X[idx]
        meta = work.iloc[idx]

        class_counts = meta["class"].value_counts()
        donor_counts = meta["donor"].value_counts()

        feat = np.concatenate([
            X_poly.mean(axis=0),
            X_poly.max(axis=0),
            X_poly.std(axis=0),
            np.array([np.log1p(len(idx))], dtype=X_poly.dtype),
        ])
        features.append(feat)

        rows.append({
            "polygon_id": polygon_id,
            "class": class_counts.index[0],
            "donor": donor_counts.index[0],
            "tma": meta["tma"].iloc[0] if "tma" in meta else "",
            "original_label": meta["original_label"].iloc[0] if "original_label" in meta else "",
            "annotation_file": meta["annotation_file"].iloc[0] if "annotation_file" in meta else "",
            "tile_count": len(idx),
        })

    return np.vstack(features), pd.DataFrame(rows)


def safe_macro_ovr_scores(
    y_true: np.ndarray,
    y_prob: np.ndarray,
    n_classes: int,
) -> tuple[float, float]:
    """Compute macro AUROC/AUPRC over classes present as both positive and negative."""
    aurocs = []
    auprcs = []

    for class_idx in range(n_classes):
        y_bin = (y_true == class_idx).astype(int)
        if y_bin.min() == y_bin.max():
            continue

        aurocs.append(roc_auc_score(y_bin, y_prob[:, class_idx]))
        auprcs.append(average_precision_score(y_bin, y_prob[:, class_idx]))

    auroc = float(np.mean(aurocs)) if aurocs else np.nan
    auprc = float(np.mean(auprcs)) if auprcs else np.nan
    return auroc, auprc


def train_and_evaluate(
    model_name: str,
    X: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    classes: list[str],
) -> tuple[dict, str, pd.DataFrame]:
    """Run donor-held-out GroupKFold cross-validation and return metrics."""
    n_splits = min(5, len(np.unique(groups)))
    if n_splits < 2:
        raise ValueError("Need at least two donor groups for grouped CV.")

    gkf = GroupKFold(n_splits=n_splits)

    auroc_scores = []
    auprc_scores = []
    bal_acc_scores = []
    f1_per_class_folds = []
    all_preds = []
    all_true = []

    for fold_idx, (train_idx, test_idx) in enumerate(gkf.split(X, y, groups), 1):
        X_train, X_test = X[train_idx], X[test_idx]
        y_train, y_test = y[train_idx], y[test_idx]

        if len(np.unique(y_train)) < 2:
            print(f"  WARNING: fold {fold_idx} skipped; training set has one class.")
            continue

        scaler = StandardScaler()
        X_train = scaler.fit_transform(X_train)
        X_test = scaler.transform(X_test)

        n_components = min(256, X_train.shape[1], X_train.shape[0])
        if n_components >= 2:
            pca = PCA(n_components=n_components)
            X_train = pca.fit_transform(X_train)
            X_test = pca.transform(X_test)

        clf = LogisticRegression(max_iter=5000, class_weight="balanced")
        clf.fit(X_train, y_train)

        fold_prob = clf.predict_proba(X_test)
        y_prob = np.zeros((len(y_test), len(classes)))
        for prob_col, class_idx in enumerate(clf.classes_):
            y_prob[:, class_idx] = fold_prob[:, prob_col]

        y_pred = clf.predict(X_test)
        auroc, auprc = safe_macro_ovr_scores(y_test, y_prob, len(classes))

        auroc_scores.append(auroc)
        auprc_scores.append(auprc)
        bal_acc_scores.append(balanced_accuracy_score(y_test, y_pred))
        f1_per_class_folds.append(
            f1_score(y_test, y_pred, average=None, labels=range(len(classes)), zero_division=0)
        )
        all_true.extend(y_test)
        all_preds.extend(y_pred)

    if not bal_acc_scores:
        raise ValueError(f"No valid CV folds for {model_name}.")

    f1_matrix = np.array(f1_per_class_folds)
    f1_means = f1_matrix.mean(axis=0)
    f1_stds = f1_matrix.std(axis=0)

    result = {
        "model": model_name,
        "balanced_accuracy": f"{np.mean(bal_acc_scores):.4f} ± {np.std(bal_acc_scores):.4f}",
        "macro_auroc": f"{np.nanmean(auroc_scores):.4f} ± {np.nanstd(auroc_scores):.4f}",
        "macro_auprc": f"{np.nanmean(auprc_scores):.4f} ± {np.nanstd(auprc_scores):.4f}",
        "_sort_bal_acc": np.mean(bal_acc_scores),
    }

    for i, cls_name in enumerate(classes):
        result[f"F1_{cls_name}"] = f"{f1_means[i]:.4f} ± {f1_stds[i]:.4f}"

    report = classification_report(
        all_true,
        all_preds,
        labels=range(len(classes)),
        target_names=classes,
        digits=4,
        zero_division=0,
    )
    cm = confusion_matrix(all_true, all_preds, labels=range(len(classes)))
    cm_df = pd.DataFrame(cm, index=classes, columns=classes)

    return result, report, cm_df


def evaluate_level(
    level: str,
    model_name: str,
    X: np.ndarray,
    df: pd.DataFrame,
    results_dir: Path,
) -> dict:
    """Evaluate one model at tile or polygon level."""
    if level == "polygon":
        X_eval, eval_df = aggregate_to_polygons(X, df)
    else:
        X_eval, eval_df = X, df

    le = LabelEncoder()
    y = le.fit_transform(eval_df["class"])
    classes = list(le.classes_)
    groups = eval_df["donor"].values

    print(f"\n[{level}] {model_name}")
    print(f"  Examples: {len(eval_df)}")
    print(f"  Classes: {classes}")
    print(f"  Donors: {len(np.unique(groups))}")
    for cls in classes:
        print(f"    {cls}: {(eval_df['class'] == cls).sum()}")

    result, report, cm_df = train_and_evaluate(model_name, X_eval, y, groups, classes)
    result["level"] = level
    result["n_examples"] = len(eval_df)
    result["n_donors"] = len(np.unique(groups))

    print(f"\n  Balanced Accuracy: {result['balanced_accuracy']}")
    print(f"  Macro AUROC:       {result['macro_auroc']}")
    print(f"  Macro AUPRC:       {result['macro_auprc']}")
    print("\n  Classification Report:")
    print(report)

    cm_path = results_dir / f"{level}_{model_name}_confusion_matrix.csv"
    cm_df.to_csv(cm_path)
    print(f"  Confusion matrix saved to: {cm_path}")
    print(f"\n{cm_df.to_string()}")

    return result


def main():
    parser = argparse.ArgumentParser(description="Train donor-held-out probes on embeddings.")
    parser.add_argument("--embeds-dir", default=str(DEFAULT_EMBEDS_DIR),
                        help="Directory containing embeddings and embedding_metadata.csv")
    parser.add_argument("--results-dir", default=str(DEFAULT_RESULTS_DIR),
                        help="Output directory for benchmark results")
    parser.add_argument("--level", choices=["tile", "polygon", "both"], default="both",
                        help="Evaluate tiles, annotation polygons, or both")
    parser.add_argument("--models", nargs="+", default=MODELS,
                        help="Model names to evaluate")
    args = parser.parse_args()

    embeds_dir = resolve_project_path(args.embeds_dir)
    results_dir = resolve_project_path(args.results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)

    meta_path = embeds_dir / "embedding_metadata.csv"
    if not meta_path.exists():
        raise FileNotFoundError(f"Metadata missing: {meta_path}")

    df = pd.read_csv(meta_path)
    levels = ["tile", "polygon"] if args.level == "both" else [args.level]

    print(f"Embeddings directory: {embeds_dir}")
    print(f"Results directory:    {results_dir}")
    print(f"Rows in metadata:     {len(df)}")

    all_results = []

    for model_name in args.models:
        emb_path = embeds_dir / f"{model_name}_embeddings.npy"
        if not emb_path.exists():
            print(f"\nSkipping {model_name} - embeddings not found: {emb_path}")
            continue

        X = np.load(emb_path)
        if len(X) != len(df):
            raise ValueError(f"Dim mismatch for {model_name}: {len(X)} embeddings vs {len(df)} metadata rows")

        print(f"\n{'=' * 60}")
        print(f"Evaluating {model_name}")
        print(f"{'=' * 60}")

        for level in levels:
            result = evaluate_level(level, model_name, X, df, results_dir)
            all_results.append(result)

    if all_results:
        res_df = pd.DataFrame(all_results).sort_values(
            ["level", "_sort_bal_acc"], ascending=[True, False]
        )
        save_df = res_df.drop(columns=["_sort_bal_acc"])
        out_csv = results_dir / "classifier_benchmark_results.csv"
        save_df.to_csv(out_csv, index=False)

        print(f"\n{'=' * 60}")
        print("BENCHMARK LEADERBOARD")
        print(f"{'=' * 60}")
        print(f"\n{save_df.to_string(index=False)}")
        print(f"\nSaved to: {out_csv}")


if __name__ == "__main__":
    main()
