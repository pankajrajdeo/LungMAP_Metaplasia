from __future__ import annotations

"""
Step 3 of the LungMAP Metaplasia Pipeline: Classifier Training & Evaluation

Trains classical probes on frozen pathology foundation-model embeddings using
subject-held-out cross-validation. Supports two evaluation units:

  - tile:    each extracted tile is one example
  - polygon: embeddings are aggregated per pathologist annotation polygon

Polygon-level evaluation is the primary readout because pathologist labels are
region-level annotations, not independent per-tile labels.

Usage:
    conda activate lungmap
    python src/classifier_training.py --embeds-dir outputs/IPF_GSE250346/training/embeddings --level both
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
from sklearn.calibration import CalibratedClassifierCV
from sklearn.preprocessing import LabelEncoder, StandardScaler

from preprocessing.sample_gsm_map import subject_id_for_folder


# ──────────────────────────────────────────────
# Configuration
# ──────────────────────────────────────────────

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_EMBEDS_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "training" / "embeddings"
DEFAULT_RESULTS_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "training" / "results_cv"

MODELS = [
    "CONCH",
    "UNI2-h",
    "Virchow2",
    "OpenMidnight",
    "CONCHv1_5",
    "GigaPath",
    "H-optimus-1",
    "GenBio-PathFM",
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


def localize_filepaths(df: pd.DataFrame) -> pd.DataFrame:
    """Rebase Colab/Drive tile paths to local project paths when possible."""
    if "filepath" not in df.columns:
        return df

    out = df.copy()

    def _fix_path(value: object) -> str:
        text = str(value)
        if Path(text).exists():
            return text
        # Support both old and new markers to ensure metadata remains valid
        for marker, target_rebase in [
            ("outputs/IPF_GSE250346/training/tiles/", "outputs/IPF_GSE250346/training/tiles/"),
            ("tiles_clean/", "outputs/IPF_GSE250346/training/tiles/")
        ]:
            if marker in text:
                rel_suffix = text[text.index(marker) + len(marker):]
                local = PROJECT_ROOT / target_rebase / rel_suffix
                if local.exists():
                    return str(local)
        return text

    out["filepath"] = out["filepath"].map(_fix_path)
    return out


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


def ensure_subject_id(df: pd.DataFrame) -> pd.DataFrame:
    """Return metadata with a subject_id column for leakage-safe grouping."""
    if "donor" not in df.columns:
        raise ValueError("Metadata must contain a donor column.")

    out = df.copy()
    if "subject_id" not in out.columns:
        out["subject_id"] = out["donor"].map(subject_id_for_folder)
    else:
        missing = out["subject_id"].isna() | (out["subject_id"].astype(str) == "")
        out.loc[missing, "subject_id"] = out.loc[missing, "donor"].map(
            subject_id_for_folder
        )
    return out


def aggregate_to_polygons(X: np.ndarray, df: pd.DataFrame) -> tuple[np.ndarray, pd.DataFrame]:
    """
    Aggregate tile embeddings to one feature vector per annotation polygon.

    Features are mean, max, and standard deviation of tile embeddings, plus a
    log tile count scalar. This keeps region-level signal while retaining a
    simple CPU-friendly classifier.
    """
    work = ensure_subject_id(df)
    work["polygon_id"] = build_polygon_id(work)

    features = []
    rows = []

    for polygon_id, idx in work.groupby("polygon_id").groups.items():
        idx = np.fromiter(idx, dtype=int)
        X_poly = X[idx]
        meta = work.iloc[idx]

        class_counts = meta["class"].value_counts()
        donor_counts = meta["donor"].value_counts()
        subject_counts = meta["subject_id"].value_counts()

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
            "subject_id": subject_counts.index[0],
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
    calibrate: bool = False,
) -> tuple[dict, str, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Run grouped cross-validation and return metrics plus OOF predictions."""
    n_splits = min(5, len(np.unique(groups)))
    if n_splits < 2:
        raise ValueError("Need at least two groups for grouped CV.")

    gkf = GroupKFold(n_splits=n_splits)

    auroc_scores = []
    auprc_scores = []
    bal_acc_scores = []
    f1_per_class_folds = []
    oof_pred = np.full(len(y), -1, dtype=int)
    oof_prob = np.full((len(y), len(classes)), np.nan, dtype=float)
    oof_fold = np.full(len(y), -1, dtype=int)
    fold_rows = []

    for fold_idx, (train_idx, test_idx) in enumerate(gkf.split(X, y, groups), 1):
        X_train, X_test = X[train_idx], X[test_idx]
        y_train, y_test = y[train_idx], y[test_idx]
        train_groups = set(groups[train_idx])
        test_groups = set(groups[test_idx])
        leaked = train_groups & test_groups
        if leaked:
            raise RuntimeError(
                f"Group leakage in fold {fold_idx}: {sorted(leaked)}"
            )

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

        base_clf = LogisticRegression(max_iter=5000, class_weight="balanced")
        if calibrate:
            n_cal_cv = min(3, len(np.unique(y_train)))
            clf = CalibratedClassifierCV(
                base_clf, method="sigmoid", cv=n_cal_cv)
        else:
            clf = base_clf
        clf.fit(X_train, y_train)

        fold_prob = clf.predict_proba(X_test)
        y_prob = np.zeros((len(y_test), len(classes)))
        for prob_col, class_idx in enumerate(clf.classes_):
            y_prob[:, class_idx] = fold_prob[:, prob_col]

        y_pred = clf.predict(X_test)
        auroc, auprc = safe_macro_ovr_scores(y_test, y_prob, len(classes))
        bal_acc = balanced_accuracy_score(y_test, y_pred)
        f1_vec = f1_score(
            y_test,
            y_pred,
            average=None,
            labels=range(len(classes)),
            zero_division=0,
        )

        auroc_scores.append(auroc)
        auprc_scores.append(auprc)
        bal_acc_scores.append(bal_acc)
        f1_per_class_folds.append(f1_vec)
        oof_pred[test_idx] = y_pred
        oof_prob[test_idx] = y_prob
        oof_fold[test_idx] = fold_idx

        fold_row = {
            "model": model_name,
            "fold": fold_idx,
            "n_test_examples": len(test_idx),
            "n_test_groups": len(test_groups),
            "balanced_accuracy": bal_acc,
            "macro_auroc": auroc,
            "macro_auprc": auprc,
            "test_groups": ";".join(sorted(map(str, test_groups))),
        }
        for i, cls_name in enumerate(classes):
            fold_row[f"F1_{cls_name}"] = f1_vec[i]
        fold_rows.append(fold_row)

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
        y[oof_pred >= 0],
        oof_pred[oof_pred >= 0],
        labels=range(len(classes)),
        target_names=classes,
        digits=4,
        zero_division=0,
    )
    cm = confusion_matrix(y[oof_pred >= 0], oof_pred[oof_pred >= 0], labels=range(len(classes)))
    cm_df = pd.DataFrame(cm, index=classes, columns=classes)

    pred_df = pd.DataFrame({
        "fold": oof_fold,
        "true_label": [classes[i] for i in y],
        "pred_label": [
            classes[i] if i >= 0 else ""
            for i in oof_pred
        ],
    })
    for i, cls_name in enumerate(classes):
        pred_df[f"prob_{cls_name}"] = oof_prob[:, i]

    return result, report, cm_df, pred_df, pd.DataFrame(fold_rows)


def evaluate_level(
    level: str,
    model_name: str,
    X: np.ndarray,
    df: pd.DataFrame,
    results_dir: Path,
    group_by: str,
    calibrate: bool = False,
) -> dict:
    """Evaluate one model at tile or polygon level."""
    if level == "polygon":
        X_eval, eval_df = aggregate_to_polygons(X, df)
    else:
        X_eval, eval_df = X, ensure_subject_id(df)

    le = LabelEncoder()
    y = le.fit_transform(eval_df["class"])
    classes = list(le.classes_)
    if group_by not in eval_df.columns:
        raise ValueError(f"Group column missing from metadata: {group_by}")
    groups = eval_df[group_by].astype(str).values

    print(f"\n[{level}] {model_name}")
    print(f"  Examples: {len(eval_df)}")
    print(f"  Classes: {classes}")
    print(f"  Group by: {group_by} ({len(np.unique(groups))} groups)")
    print(f"  Donors: {eval_df['donor'].nunique()}")
    print(f"  Subjects: {eval_df['subject_id'].nunique()}")
    for cls in classes:
        print(f"    {cls}: {(eval_df['class'] == cls).sum()}")

    result, report, cm_df, pred_df, fold_df = train_and_evaluate(
        model_name, X_eval, y, groups, classes, calibrate=calibrate
    )
    result["level"] = level
    result["n_examples"] = len(eval_df)
    result["group_by"] = group_by
    result["n_groups"] = len(np.unique(groups))
    result["n_donors"] = eval_df["donor"].nunique()
    result["n_subjects"] = eval_df["subject_id"].nunique()

    print(f"\n  Balanced Accuracy: {result['balanced_accuracy']}")
    print(f"  Macro AUROC:       {result['macro_auroc']}")
    print(f"  Macro AUPRC:       {result['macro_auprc']}")
    print("\n  Classification Report:")
    print(report)

    cm_path = results_dir / f"{level}_{model_name}_confusion_matrix.csv"
    cm_df.to_csv(cm_path)
    print(f"  Confusion matrix saved to: {cm_path}")
    print(f"\n{cm_df.to_string()}")

    pred_out = pd.concat(
        [
            eval_df.reset_index(drop=True),
            pred_df.reset_index(drop=True),
        ],
        axis=1,
    )
    pred_out.insert(0, "model", model_name)
    pred_out.insert(1, "level", level)
    pred_out.insert(2, "group_by", group_by)
    pred_out.insert(3, "cv_group", pred_out[group_by].astype(str))
    pred_path = results_dir / f"{level}_{model_name}_oof_predictions.csv"
    pred_out.to_csv(pred_path, index=False)
    print(f"  OOF predictions saved to: {pred_path}")

    fold_df.insert(0, "level", level)
    fold_df.insert(1, "group_by", group_by)
    fold_path = results_dir / f"{level}_{model_name}_fold_metrics.csv"
    fold_df.to_csv(fold_path, index=False)

    report_path = results_dir / f"{level}_{model_name}_classification_report.txt"
    report_path.write_text(report)

    return result


def run_ensemble(
    results_dir: Path,
    models: list[str],
    levels: list[str],
) -> list[dict]:
    """Average OOF probabilities from multiple foundation models.

    Each model is treated as an independent 'expert'.  The ensemble
    prediction is the class with the highest mean probability.
    Agreement counts per example enable candidate triage: high-agreement
    regions are confident detections; low-agreement regions are
    morphologically ambiguous and useful for pathologist review.
    """
    all_results: list[dict] = []

    for level in levels:
        model_dfs: dict[str, pd.DataFrame] = {}
        for model_name in models:
            path = results_dir / f"{level}_{model_name}_oof_predictions.csv"
            if not path.exists():
                print(f"  [skip] {path.name} not found")
                continue
            model_dfs[model_name] = pd.read_csv(path)

        if len(model_dfs) < 2:
            print(f"  Need >=2 models for {level} ensemble, "
                  f"have {len(model_dfs)}")
            continue

        ref_name = next(iter(model_dfs))
        ref_df = model_dfs[ref_name]
        prob_cols = [c for c in ref_df.columns if c.startswith("prob_")]
        classes = [c.replace("prob_", "") for c in prob_cols]
        n = len(ref_df)
        n_models = len(model_dfs)

        # Verify row counts match
        for mn, mdf in model_dfs.items():
            if len(mdf) != n:
                raise ValueError(
                    f"Row-count mismatch: {ref_name}={n}, {mn}={len(mdf)}")

        # Average probabilities across models
        avg_probs = np.zeros((n, len(prob_cols)))
        for mdf in model_dfs.values():
            avg_probs += mdf[prob_cols].values
        avg_probs /= n_models

        # Ensemble predictions + per-example agreement
        ens_pred_idx = avg_probs.argmax(axis=1)
        ens_labels = np.array([classes[i] for i in ens_pred_idx])
        agree_count = np.zeros(n, dtype=int)
        for mdf in model_dfs.values():
            agree_count += (
                mdf["pred_label"].values == ens_labels
            ).astype(int)

        # Metrics on valid (in-fold) rows only
        valid = ref_df["fold"].values >= 0
        le = LabelEncoder().fit(classes)
        y_true = le.transform(ref_df["true_label"].values[valid])
        y_pred = le.transform(ens_labels[valid])
        y_prob = avg_probs[valid]

        bal_acc = balanced_accuracy_score(y_true, y_pred)
        f1_vec = f1_score(
            y_true, y_pred, average=None,
            labels=range(len(classes)), zero_division=0)
        auroc, auprc = safe_macro_ovr_scores(
            y_true, y_prob, len(classes))

        ens_tag = "ENSEMBLE(" + "+".join(model_dfs.keys()) + ")"
        result: dict = {
            "model": ens_tag,
            "balanced_accuracy": f"{bal_acc:.4f}",
            "macro_auroc": f"{auroc:.4f}",
            "macro_auprc": f"{auprc:.4f}",
            "_sort_bal_acc": bal_acc,
            "level": level,
            "n_examples": int(valid.sum()),
            "group_by": "ensemble",
            "n_groups": n_models,
            "n_donors": (
                ref_df["donor"].nunique() if "donor" in ref_df else ""),
            "n_subjects": (
                ref_df["subject_id"].nunique()
                if "subject_id" in ref_df else ""),
        }
        for i, cls in enumerate(classes):
            result[f"F1_{cls}"] = f"{f1_vec[i]:.4f}"

        # ── Persist outputs ──
        cm = confusion_matrix(
            y_true, y_pred, labels=range(len(classes)))
        cm_df = pd.DataFrame(cm, index=classes, columns=classes)
        cm_df.to_csv(
            results_dir / f"{level}_ENSEMBLE_confusion_matrix.csv")

        report = classification_report(
            y_true, y_pred, labels=range(len(classes)),
            target_names=classes, digits=4, zero_division=0)
        (results_dir /
         f"{level}_ENSEMBLE_classification_report.txt"
         ).write_text(report)

        ens_out = ref_df.copy()
        ens_out["model"] = ens_tag
        for i, pc in enumerate(prob_cols):
            ens_out[pc] = avg_probs[:, i]
        ens_out["pred_label"] = ens_labels
        ens_out["n_models_agree"] = agree_count
        ens_out["agreement_frac"] = agree_count / n_models
        ens_path = (
            results_dir / f"{level}_ENSEMBLE_oof_predictions.csv")
        ens_out.to_csv(ens_path, index=False)

        print(f"\n[{level}] {ens_tag}")
        print(f"  Balanced Accuracy: {bal_acc:.4f}")
        print(f"  Macro AUROC:       {auroc:.4f}")
        print(f"  Macro AUPRC:       {auprc:.4f}")
        for i, cls in enumerate(classes):
            print(f"  F1 {cls}: {f1_vec[i]:.4f}")
        print(f"\n{cm_df.to_string()}")
        print(f"\n  Saved: {ens_path.name}")

        all_results.append(result)

    return all_results


def main():
    parser = argparse.ArgumentParser(description="Train grouped-CV probes on embeddings.")
    parser.add_argument("--embeds-dir", default=str(DEFAULT_EMBEDS_DIR),
                        help="Directory containing embeddings and embedding_metadata.csv")
    parser.add_argument("--results-dir", default=str(DEFAULT_RESULTS_DIR),
                        help="Output directory for benchmark results")
    parser.add_argument("--level", choices=["tile", "polygon", "both"], default="both",
                        help="Evaluate tiles, annotation polygons, or both")
    parser.add_argument("--models", nargs="+", default=MODELS,
                        help="Model names to evaluate")
    parser.add_argument("--group-by", choices=["subject_id", "donor"], default="subject_id",
                        help="Grouping column for CV. Default subject_id prevents leakage "
                             "between multiple cores from the same biological donor. "
                             "Use donor only for legacy folder-held-out comparison.")
    parser.add_argument("--calibrate", action="store_true",
                        help="Use Platt-scaled (sigmoid) probability calibration "
                             "inside each CV fold.  Produces honest confidence "
                             "scores for downstream ranking and Xenium scatter plots.")
    parser.add_argument("--ensemble", action="store_true",
                        help="After individual models, compute an ensemble by "
                             "averaging OOF probabilities from the top encoders.")
    parser.add_argument("--ensemble-models", nargs="+",
                        default=["H-optimus-1", "Virchow2", "UNI2-h", "OpenMidnight"],
                        help="Models to include in the ensemble (default: top 4)")
    args = parser.parse_args()

    embeds_dir = resolve_project_path(args.embeds_dir)
    results_dir = resolve_project_path(args.results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)

    meta_path = embeds_dir / "embedding_metadata.csv"
    if not meta_path.exists():
        raise FileNotFoundError(f"Metadata missing: {meta_path}")

    df = ensure_subject_id(localize_filepaths(pd.read_csv(meta_path)))
    levels = ["tile", "polygon"] if args.level == "both" else [args.level]

    print(f"Embeddings directory: {embeds_dir}")
    print(f"Results directory:    {results_dir}")
    print(f"Rows in metadata:     {len(df)}")
    print(f"Donor folders:        {df['donor'].nunique()}")
    print(f"Subject groups:       {df['subject_id'].nunique()}")
    print(f"CV group-by:          {args.group_by}")
    print(f"Calibration:          {'ON (Platt sigmoid)' if args.calibrate else 'OFF'}")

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
            result = evaluate_level(
                level, model_name, X, df, results_dir, args.group_by,
                calibrate=args.calibrate,
            )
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

    # ── Ensemble evaluation ──
    if args.ensemble:
        print(f"\n{'=' * 60}")
        print("ENSEMBLE EVALUATION")
        print(f"{'=' * 60}")
        ens_results = run_ensemble(
            results_dir, args.ensemble_models, levels)
        if ens_results:
            all_results.extend(ens_results)
            res_df = pd.DataFrame(all_results)
            if "_sort_bal_acc" in res_df.columns:
                res_df = res_df.sort_values(
                    ["level", "_sort_bal_acc"],
                    ascending=[True, False])
                save_df = res_df.drop(columns=["_sort_bal_acc"])
            else:
                save_df = res_df
            out_csv = results_dir / "classifier_benchmark_results.csv"
            save_df.to_csv(out_csv, index=False)
            print(f"\nUpdated leaderboard with ensemble: {out_csv}")


if __name__ == "__main__":
    main()
