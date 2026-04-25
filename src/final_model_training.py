"""
Final Tile-Level Classifier — IPF Full-Tissue Discovery Pipeline (Script 1/4)

Trains a calibrated logistic regression on ALL labeled tile embeddings (no
hold-out fold) and saves the complete sklearn pipeline as .joblib files.

This is a DEPLOYMENT model:
  - Trained on all 2,534 labeled tiles
  - Evaluation metrics come from the existing OOF benchmark
    (outputs/IPF_GSE250346/training/results_cv/), NOT from this model's own predictions
  - Do NOT report accuracy of this model on its own training data

Pipeline:
    StandardScaler → PCA(min(256, n_features, n_samples))
      → CalibratedClassifierCV(
          LogisticRegression(max_iter=5000, class_weight="balanced"),
          method="sigmoid", cv=3
        )

Usage:
    python src/final_model_training.py --model H-optimus-1
    python src/final_model_training.py --model GenBio-PathFM   # A/B test
    python src/final_model_training.py --model H-optimus-1 --output-dir outputs/IPF_GSE250346/training/models/tile_classifier
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.calibration import CalibratedClassifierCV
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import LabelEncoder, StandardScaler


PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_EMBEDS_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "training" / "embeddings"
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "training" / "models" / "tile_classifier"


def resolve_project_path(path_arg: str | Path) -> Path:
    path = Path(path_arg)
    if path.is_absolute():
        return path
    return PROJECT_ROOT / path


def main():
    parser = argparse.ArgumentParser(
        description="Train and save a tile-level deployment classifier.")
    parser.add_argument(
        "--model", required=True,
        help="Foundation model name (must match embedding .npy filename)")
    parser.add_argument(
        "--embeds-dir", default=str(DEFAULT_EMBEDS_DIR),
        help="Directory containing embedding .npy files + embedding_metadata.csv")
    parser.add_argument(
        "--output-dir", default=str(DEFAULT_OUTPUT_DIR),
        help="Directory to save .joblib model artifacts")
    parser.add_argument(
        "--n-components", type=int, default=256,
        help="Max PCA components (default: 256)")
    args = parser.parse_args()

    embeds_dir = resolve_project_path(args.embeds_dir)
    output_dir = resolve_project_path(args.output_dir)
    model_name = args.model

    # ── Load embeddings + metadata ──
    emb_path = embeds_dir / f"{model_name}_embeddings.npy"
    meta_path = embeds_dir / "embedding_metadata.csv"

    if not emb_path.exists():
        print(f"ERROR: Embeddings not found: {emb_path}")
        sys.exit(1)
    if not meta_path.exists():
        print(f"ERROR: Metadata not found: {meta_path}")
        sys.exit(1)

    X = np.load(emb_path)
    df = pd.read_csv(meta_path)

    print(f"Model:           {model_name}")
    print(f"Embeddings:      {X.shape}  (tiles × dims)")
    print(f"Metadata rows:   {len(df)}")

    if len(X) != len(df):
        print(f"ERROR: Embeddings ({len(X)}) and metadata ({len(df)}) row mismatch")
        sys.exit(1)

    # ── Encode labels ──
    le = LabelEncoder()
    y = le.fit_transform(df["class"].values)
    classes = list(le.classes_)
    n_classes = len(classes)

    print(f"Classes ({n_classes}): {classes}")
    for cls in classes:
        count = (df["class"] == cls).sum()
        print(f"  {cls}: {count}")

    # ── Fit pipeline: Scaler → PCA → Calibrated LR ──
    print(f"\nFitting pipeline...")

    # 1. StandardScaler
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)
    print(f"  Scaler: {X.shape[1]}-d → {X_scaled.shape[1]}-d")

    # 2. PCA
    n_components = min(args.n_components, X_scaled.shape[1], X_scaled.shape[0])
    pca = PCA(n_components=n_components, random_state=42)
    X_pca = pca.fit_transform(X_scaled)
    var_explained = pca.explained_variance_ratio_.sum()
    print(f"  PCA: {X_scaled.shape[1]}-d → {n_components}-d "
          f"({var_explained:.1%} variance retained)")

    # 3. Calibrated Logistic Regression
    n_cal_cv = min(3, len(np.unique(y)))
    base_clf = LogisticRegression(
        max_iter=5000, class_weight="balanced", random_state=42)
    clf = CalibratedClassifierCV(
        base_clf, method="sigmoid", cv=n_cal_cv)
    clf.fit(X_pca, y)
    print(f"  Classifier: CalibratedClassifierCV("
          f"LR(balanced), sigmoid, cv={n_cal_cv})")

    # ── Sanity check: predict on training data ──
    # NOTE: this is NOT an evaluation metric — it's only to verify the
    # pipeline produces valid output shapes and non-degenerate probabilities.
    probs = clf.predict_proba(X_pca)
    preds = clf.predict(X_pca)
    train_acc = (preds == y).mean()
    print(f"\n  Training set sanity check (NOT a reported metric):")
    print(f"    Accuracy: {train_acc:.4f}")
    print(f"    Prob shape: {probs.shape}")
    print(f"    Mean max_prob: {probs.max(axis=1).mean():.4f}")

    # ── Save artifacts ──
    output_dir.mkdir(parents=True, exist_ok=True)

    # Use model name in filenames to support A/B testing
    prefix = model_name.replace("/", "_")

    joblib.dump(scaler, output_dir / f"{prefix}_scaler.joblib")
    joblib.dump(pca, output_dir / f"{prefix}_pca.joblib")
    joblib.dump(clf, output_dir / f"{prefix}_classifier.joblib")
    joblib.dump(le, output_dir / f"{prefix}_label_encoder.joblib")

    metadata = {
        "model_name": model_name,
        "input_dim": int(X.shape[1]),
        "n_pca_components": int(n_components),
        "pca_variance_retained": float(var_explained),
        "n_train_tiles": int(len(X)),
        "n_classes": n_classes,
        "classes": classes,
        "class_counts": {cls: int((df["class"] == cls).sum()) for cls in classes},
        "classifier": "CalibratedClassifierCV(LogisticRegression(balanced), sigmoid)",
        "training_date": datetime.now().isoformat(),
        "embeds_dir": str(embeds_dir),
        "note": "Deployment model trained on ALL tiles. "
                "Evaluation metrics are from the OOF benchmark in "
                "outputs/IPF_GSE250346/training/results_cv/, not from this model.",
    }
    meta_out = output_dir / f"{prefix}_metadata.json"
    with open(meta_out, "w") as f:
        json.dump(metadata, f, indent=2)

    print(f"\nSaved to: {output_dir}/")
    for f in sorted(output_dir.glob(f"{prefix}_*")):
        size = f.stat().st_size
        print(f"  {f.name}  ({size / 1024:.1f} KB)")

    # ── Verify reload ──
    print(f"\nVerification: reloading and predicting...")
    scaler2 = joblib.load(output_dir / f"{prefix}_scaler.joblib")
    pca2 = joblib.load(output_dir / f"{prefix}_pca.joblib")
    clf2 = joblib.load(output_dir / f"{prefix}_classifier.joblib")
    le2 = joblib.load(output_dir / f"{prefix}_label_encoder.joblib")

    # Test with a random input of the correct dimension
    rng = np.random.default_rng(42)
    X_test = rng.standard_normal((5, X.shape[1])).astype(np.float32)
    X_test_pca = pca2.transform(scaler2.transform(X_test))
    probs_test = clf2.predict_proba(X_test_pca)
    labels_test = le2.inverse_transform(clf2.predict(X_test_pca))

    assert probs_test.shape == (5, n_classes), \
        f"Shape mismatch: {probs_test.shape} != (5, {n_classes})"
    assert all(l in classes for l in labels_test), \
        f"Unknown labels: {labels_test}"

    print(f"  ✅ Reload OK. predict_proba shape: {probs_test.shape}")
    print(f"  ✅ Labels: {list(labels_test)}")
    print(f"\nDone. Model ready for full-tissue inference.")


if __name__ == "__main__":
    main()
