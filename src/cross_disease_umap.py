#!/usr/bin/env python3
"""
Build shared IPF/BPD UMAP spaces from full-tissue foundation-model embeddings.

Each foundation model has its own latent space, so the script fits one shared
IPF+BPD UMAP per model. It also builds an optional three-model ensemble space by
concatenating balanced PCA features from the three model-specific embeddings.
"""

from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import umap
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler, normalize


PROJECT_ROOT = Path(__file__).resolve().parents[1]

IPF_PRED_DIR = PROJECT_ROOT / "outputs" / "IPF_GSE250346" / "full_tissue_inference" / "predictions"
BPD_PRED_DIR = PROJECT_ROOT / "outputs" / "BPD_GSE297945" / "whole_tma_inference" / "predictions"
DEFAULT_OUT_DIR = PROJECT_ROOT / "outputs" / "cross_disease_umap" / "shared_latent_space"


@dataclass(frozen=True)
class ModelConfig:
    display_name: str
    pred_dir: str
    embedding_tag: str
    output_tag: str


MODELS = [
    ModelConfig("GenBio-PathFM", "genbio_pathfm", "GenBio-PathFM", "genbio_pathfm"),
    ModelConfig("H-optimus-1", "hoptimus_1", "H-optimus-1", "hoptimus_1"),
    ModelConfig("Virchow2", "virchow2", "Virchow2", "virchow2"),
]

CLASS_LABELS = {
    "airway_epithelial_remodeling": "AER",
    "fibrotic_remodeling": "FR",
    "normal_airway": "Normal airway",
    "preserved_alveoli": "PA",
}
CLASS_COLORS = {
    "AER": "#c44e52",
    "FR": "#dd8452",
    "Normal airway": "#4c72b0",
    "PA": "#55a868",
    "No majority": "#8c8c8c",
}
CLASS_ORDER = ["PA", "FR", "AER", "Normal airway", "No majority"]
COHORT_COLORS = {
    "IPF": "#2166ac",
    "BPD": "#b2182b",
}


def read_predictions(base_dir: Path, model: ModelConfig) -> pd.DataFrame:
    path = base_dir / model.pred_dir / "all_tile_predictions.csv"
    df = pd.read_csv(path)
    needed = ["tile_id", "donor", "pred_class", "max_prob", "entropy", "x", "y"]
    missing = [col for col in needed if col not in df.columns]
    if missing:
        raise ValueError(f"{path} is missing required columns: {missing}")
    return df


def compact_metadata(df: pd.DataFrame, cohort: str, model: ModelConfig) -> pd.DataFrame:
    cols = [
        "tile_id",
        "donor",
        "tma",
        "slide",
        "pdl_id",
        "x",
        "y",
        "in_any_annotation",
        "overlap_supervised_class",
        "pred_class",
        "max_prob",
        "entropy",
        "filepath",
    ]
    out = df[[col for col in cols if col in df.columns]].copy()
    out.insert(0, "cohort", cohort)
    out.insert(1, "model", model.display_name)
    out["pred_class_full"] = out["pred_class"]
    out["pred_class"] = out["pred_class"].map(CLASS_LABELS).fillna(out["pred_class"])
    return out


def load_ipf_model(model: ModelConfig) -> tuple[np.ndarray, pd.DataFrame]:
    pred = read_predictions(IPF_PRED_DIR, model)
    embeds_dir = IPF_PRED_DIR / "embeddings"
    arrays = []
    meta_parts = []

    for donor, donor_pred in pred.groupby("donor", sort=False):
        emb_path = embeds_dir / f"{donor}_{model.embedding_tag}_embeddings.npy"
        if not emb_path.exists():
            raise FileNotFoundError(emb_path)
        arr = np.load(emb_path)
        if arr.shape[0] != len(donor_pred):
            raise ValueError(
                f"{emb_path.name} has {arr.shape[0]} rows, but {donor} has "
                f"{len(donor_pred)} prediction rows."
            )
        arrays.append(arr.astype(np.float32, copy=False))
        meta_parts.append(donor_pred)

    embeddings = np.concatenate(arrays, axis=0)
    meta = compact_metadata(pd.concat(meta_parts, ignore_index=True), "IPF", model)
    return embeddings, meta


def load_bpd_model(model: ModelConfig) -> tuple[np.ndarray, pd.DataFrame]:
    pred = read_predictions(BPD_PRED_DIR, model)
    embeds_dir = BPD_PRED_DIR / "embeddings"
    emb_path = embeds_dir / f"GSE297945_{model.embedding_tag}_embeddings.npy"
    meta_path = embeds_dir / f"GSE297945_{model.embedding_tag}_tile_metadata.csv"
    if not emb_path.exists():
        raise FileNotFoundError(emb_path)
    if not meta_path.exists():
        raise FileNotFoundError(meta_path)

    embeddings = np.load(emb_path).astype(np.float32, copy=False)
    emb_meta = pd.read_csv(meta_path, usecols=["tile_id"])
    if embeddings.shape[0] != len(emb_meta):
        raise ValueError(f"{emb_path.name} rows do not match {meta_path.name}")

    pred_by_tile = pred.set_index("tile_id", drop=False)
    missing = sorted(set(emb_meta["tile_id"]) - set(pred_by_tile.index))
    if missing:
        raise ValueError(f"{len(missing)} BPD embedding rows lack predictions; first={missing[0]}")
    ordered_pred = pred_by_tile.loc[emb_meta["tile_id"]].reset_index(drop=True)
    meta = compact_metadata(ordered_pred, "BPD", model)
    return embeddings, meta


def load_model_space(model: ModelConfig) -> tuple[np.ndarray, pd.DataFrame]:
    ipf_x, ipf_meta = load_ipf_model(model)
    bpd_x, bpd_meta = load_bpd_model(model)
    if ipf_x.shape[1] != bpd_x.shape[1]:
        raise ValueError(f"{model.display_name} IPF/BPD embedding dimensions differ")
    embeddings = np.concatenate([ipf_x, bpd_x], axis=0)
    meta = pd.concat([ipf_meta, bpd_meta], ignore_index=True)
    return embeddings, meta


def pca_features(
    embeddings: np.ndarray,
    pca_components: int,
    random_state: int,
    standardize: bool = True,
) -> tuple[np.ndarray, dict[str, float]]:
    if not np.isfinite(embeddings).all():
        raise ValueError("Embeddings contain NaN or Inf values")
    normalized = normalize(embeddings, norm="l2", axis=1, copy=False)
    n_components = min(pca_components, normalized.shape[0] - 1, normalized.shape[1])
    pca = PCA(n_components=n_components, svd_solver="randomized", random_state=random_state)
    features = pca.fit_transform(normalized)
    if standardize:
        features = StandardScaler().fit_transform(features)
    info = {
        "pca_components": int(n_components),
        "pca_explained_variance": float(pca.explained_variance_ratio_.sum()),
    }
    return features.astype(np.float32, copy=False), info


def fit_umap(features: np.ndarray, args: argparse.Namespace) -> np.ndarray:
    reducer = umap.UMAP(
        n_components=2,
        n_neighbors=args.n_neighbors,
        min_dist=args.min_dist,
        metric=args.metric,
        random_state=args.random_state,
        low_memory=True,
    )
    return reducer.fit_transform(features).astype(np.float32, copy=False)


def centroid_distance(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.linalg.norm(a.mean(axis=0) - b.mean(axis=0)))


def centroid_cosine_distance(a: np.ndarray, b: np.ndarray) -> float:
    ca = a.mean(axis=0)
    cb = b.mean(axis=0)
    denom = np.linalg.norm(ca) * np.linalg.norm(cb)
    if denom == 0:
        return float("nan")
    return float(1.0 - np.dot(ca, cb) / denom)


def calculate_metrics(space_name: str, features: np.ndarray, coords: np.ndarray, meta: pd.DataFrame) -> list[dict]:
    rows: list[dict] = []
    ipf = meta["cohort"].eq("IPF").to_numpy()
    bpd = meta["cohort"].eq("BPD").to_numpy()
    rows.append(
        {
            "space": space_name,
            "comparison": "cohort_centroid",
            "class": "all",
            "n_ipf": int(ipf.sum()),
            "n_bpd": int(bpd.sum()),
            "latent_cosine_distance": centroid_cosine_distance(features[ipf], features[bpd]),
            "umap_centroid_distance": centroid_distance(coords[ipf], coords[bpd]),
        }
    )
    for cls in CLASS_ORDER:
        ipf_cls = ipf & meta["pred_class"].eq(cls).to_numpy()
        bpd_cls = bpd & meta["pred_class"].eq(cls).to_numpy()
        if ipf_cls.sum() == 0 or bpd_cls.sum() == 0:
            continue
        rows.append(
            {
                "space": space_name,
                "comparison": "same_predicted_class_centroid",
                "class": cls,
                "n_ipf": int(ipf_cls.sum()),
                "n_bpd": int(bpd_cls.sum()),
                "latent_cosine_distance": centroid_cosine_distance(features[ipf_cls], features[bpd_cls]),
                "umap_centroid_distance": centroid_distance(coords[ipf_cls], coords[bpd_cls]),
            }
        )
    return rows


def save_coordinates(out_dir: Path, tag: str, meta: pd.DataFrame, coords: np.ndarray) -> Path:
    coord_df = meta.copy()
    coord_df.insert(2, "umap_1", coords[:, 0])
    coord_df.insert(3, "umap_2", coords[:, 1])
    out_path = out_dir / f"{tag}_shared_umap_coordinates.csv"
    coord_df.to_csv(out_path, index=False)
    return out_path


def plot_cohort(coords: np.ndarray, meta: pd.DataFrame, title: str, out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(9, 7), dpi=180)
    for cohort in ["IPF", "BPD"]:
        mask = meta["cohort"].eq(cohort).to_numpy()
        ax.scatter(
            coords[mask, 0],
            coords[mask, 1],
            s=7,
            alpha=0.35,
            c=COHORT_COLORS[cohort],
            linewidths=0,
            label=f"{cohort} (n={mask.sum():,})",
        )
        centroid = coords[mask].mean(axis=0)
        ax.scatter(
            centroid[0],
            centroid[1],
            s=160,
            c=COHORT_COLORS[cohort],
            edgecolor="black",
            linewidth=1.0,
            marker="X",
        )
    ax.set_title(title, fontsize=13, weight="bold")
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.legend(frameon=False, loc="best")
    ax.grid(alpha=0.18)
    sns.despine(ax=ax)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def plot_class_split(coords: np.ndarray, meta: pd.DataFrame, title: str, out_path: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(14, 6), dpi=180, sharex=True, sharey=True)
    for ax, cohort in zip(axes, ["IPF", "BPD"]):
        cohort_mask = meta["cohort"].eq(cohort).to_numpy()
        for cls in CLASS_ORDER:
            mask = cohort_mask & meta["pred_class"].eq(cls).to_numpy()
            if mask.sum() == 0:
                continue
            ax.scatter(
                coords[mask, 0],
                coords[mask, 1],
                s=7,
                alpha=0.40,
                c=CLASS_COLORS[cls],
                linewidths=0,
                label=f"{cls} (n={mask.sum():,})",
            )
        ax.set_title(cohort, fontsize=12, weight="bold")
        ax.set_xlabel("UMAP 1")
        ax.grid(alpha=0.16)
        ax.legend(frameon=False, markerscale=2, fontsize=8)
        sns.despine(ax=ax)
    axes[0].set_ylabel("UMAP 2")
    fig.suptitle(title, fontsize=14, weight="bold")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def plot_overview(results: list[dict], out_path: Path) -> None:
    n = len(results)
    fig, axes = plt.subplots(2, 2, figsize=(14, 12), dpi=180)
    for ax, result in zip(axes.ravel(), results):
        coords = result["coords"]
        meta = result["meta"]
        for cohort in ["IPF", "BPD"]:
            mask = meta["cohort"].eq(cohort).to_numpy()
            ax.scatter(
                coords[mask, 0],
                coords[mask, 1],
                s=4,
                alpha=0.28,
                c=COHORT_COLORS[cohort],
                linewidths=0,
                label=cohort,
            )
        ax.set_title(result["display_name"], fontsize=11, weight="bold")
        ax.set_xlabel("UMAP 1")
        ax.set_ylabel("UMAP 2")
        ax.grid(alpha=0.13)
        sns.despine(ax=ax)
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    handles, labels = axes.ravel()[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, loc="upper center", ncol=2)
    fig.suptitle("Shared IPF/BPD UMAP Spaces by Cohort", fontsize=15, weight="bold", y=0.98)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(out_path)
    plt.close(fig)


def write_summary(
    out_dir: Path,
    results: list[dict],
    metrics: pd.DataFrame,
    args: argparse.Namespace,
) -> None:
    lines = [
        "# Shared IPF/BPD UMAP Output Summary",
        "",
        "This folder contains unified IPF+BPD UMAP projections for the three shared foundation models and a balanced three-model ensemble space.",
        "",
        "## Method",
        "",
        f"- Input rows per space: 8,879 IPF full-tissue tiles + 5,465 BPD whole-TMA tiles = 14,344 tiles.",
        f"- Preprocessing: L2 normalization, PCA to up to {args.pca_components} components per model, standardization, then UMAP.",
        f"- UMAP settings: n_neighbors={args.n_neighbors}, min_dist={args.min_dist}, metric={args.metric}, random_state={args.random_state}.",
        "- Ensemble space: standardized PCA features from GenBio-PathFM, H-optimus-1, and Virchow2 concatenated before UMAP.",
        "",
        "## Outputs",
        "",
    ]
    for result in results:
        tag = result["tag"]
        lines.extend(
            [
                f"- `{tag}_shared_umap_coordinates.csv`",
                f"- `figures/{tag}_umap_by_cohort.png`",
                f"- `figures/{tag}_umap_by_predicted_class.png`",
            ]
        )
    lines.extend(
        [
            "- `figures/shared_umap_overview_by_cohort.png`",
            "- `domain_shift_metrics.csv`",
            "- `run_metadata.json`",
            "",
            "## Domain-Shift Metrics",
            "",
            "Centroid distances are descriptive geometry in each fitted space; use them to prioritize visual interpretation, not as inferential statistics.",
            "",
            metrics.round(4).to_markdown(index=False),
            "",
        ]
    )
    (out_dir / "README.md").write_text("\n".join(lines))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Create shared IPF/BPD UMAP visualizations.")
    parser.add_argument("--out-dir", default=str(DEFAULT_OUT_DIR))
    parser.add_argument("--pca-components", type=int, default=50)
    parser.add_argument("--n-neighbors", type=int, default=30)
    parser.add_argument("--min-dist", type=float, default=0.15)
    parser.add_argument("--metric", default="cosine")
    parser.add_argument("--random-state", type=int, default=42)
    parser.add_argument(
        "--skip-ensemble",
        action="store_true",
        help="Only generate per-model spaces; do not concatenate the three PCA spaces.",
    )
    return parser.parse_args()


def majority_vote(labels: pd.DataFrame) -> pd.Series:
    def vote(row: pd.Series) -> str:
        counts = row.value_counts()
        if counts.iloc[0] >= 2:
            return str(counts.index[0])
        return "No majority"

    return labels.apply(vote, axis=1)


def main() -> None:
    args = parse_args()
    out_dir = Path(args.out_dir)
    fig_dir = out_dir / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    results: list[dict] = []
    metrics_rows: list[dict] = []
    per_model_features: list[np.ndarray] = []
    per_model_class_labels: list[pd.Series] = []
    base_meta: pd.DataFrame | None = None
    run_info = {"spaces": [], "args": vars(args)}

    for model in MODELS:
        print(f"\n=== {model.display_name} ===")
        embeddings, meta = load_model_space(model)
        print(f"Loaded embeddings: {embeddings.shape}")
        features, info = pca_features(embeddings, args.pca_components, args.random_state)
        print(f"PCA features: {features.shape}; explained variance={info['pca_explained_variance']:.3f}")
        coords = fit_umap(features, args)
        coord_path = save_coordinates(out_dir, model.output_tag, meta, coords)
        plot_cohort(coords, meta, f"{model.display_name}: Shared IPF/BPD UMAP", fig_dir / f"{model.output_tag}_umap_by_cohort.png")
        plot_class_split(
            coords,
            meta,
            f"{model.display_name}: Shared UMAP by Predicted Class",
            fig_dir / f"{model.output_tag}_umap_by_predicted_class.png",
        )
        metrics_rows.extend(calculate_metrics(model.display_name, features, coords, meta))
        result = {
            "tag": model.output_tag,
            "display_name": model.display_name,
            "meta": meta,
            "coords": coords,
            "coord_path": str(coord_path.relative_to(PROJECT_ROOT)),
            **info,
        }
        results.append(result)
        run_info["spaces"].append({k: v for k, v in result.items() if k not in {"meta", "coords"}})

        per_model_features.append(features)
        per_model_class_labels.append(meta["pred_class"].copy())
        if base_meta is None:
            base_meta = meta.copy()
            base_meta["model"] = "Three-model ensemble"
        elif not base_meta["tile_id"].equals(meta["tile_id"]):
            raise ValueError(f"Tile order mismatch while preparing ensemble at {model.display_name}")

    if not args.skip_ensemble:
        print("\n=== Three-model ensemble ===")
        if base_meta is None:
            raise RuntimeError("No model spaces loaded.")
        class_votes = pd.concat(per_model_class_labels, axis=1)
        base_meta["pred_class_full"] = "cross_model_majority_vote"
        base_meta["pred_class"] = majority_vote(class_votes)
        ensemble_features = np.concatenate(per_model_features, axis=1)
        ensemble_features = StandardScaler().fit_transform(ensemble_features).astype(np.float32, copy=False)
        print(f"Ensemble features: {ensemble_features.shape}")
        coords = fit_umap(ensemble_features, args)
        tag = "three_model_ensemble"
        coord_path = save_coordinates(out_dir, tag, base_meta, coords)
        plot_cohort(coords, base_meta, "Three-model Ensemble: Shared IPF/BPD UMAP", fig_dir / f"{tag}_umap_by_cohort.png")
        plot_class_split(
            coords,
            base_meta,
            "Three-model Ensemble: Shared UMAP by Predicted Class",
            fig_dir / f"{tag}_umap_by_predicted_class.png",
        )
        metrics_rows.extend(calculate_metrics("Three-model ensemble", ensemble_features, coords, base_meta))
        result = {
            "tag": tag,
            "display_name": "Three-model ensemble",
            "meta": base_meta,
            "coords": coords,
            "coord_path": str(coord_path.relative_to(PROJECT_ROOT)),
            "pca_components": int(ensemble_features.shape[1]),
            "pca_explained_variance": float("nan"),
        }
        results.append(result)
        run_info["spaces"].append({k: v for k, v in result.items() if k not in {"meta", "coords"}})

    plot_overview(results, fig_dir / "shared_umap_overview_by_cohort.png")
    metrics = pd.DataFrame(metrics_rows)
    metrics.to_csv(out_dir / "domain_shift_metrics.csv", index=False)
    (out_dir / "run_metadata.json").write_text(json.dumps(run_info, indent=2))
    write_summary(out_dir, results, metrics, args)

    print(f"\nWrote shared UMAP outputs to: {out_dir.relative_to(PROJECT_ROOT)}")


if __name__ == "__main__":
    main()
