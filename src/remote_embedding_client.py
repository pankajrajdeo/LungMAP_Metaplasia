"""
Remote Embedding Client for Full-Tissue Tiles

Streams local tile PNGs to a remote FastAPI embedding server (for example a
Colab GPU notebook) and saves per-donor embedding matrices locally.

This is the embedding-only companion to `src/full_tissue_inference.py`.
Use it when you want to precompute embeddings for one or more models before
running local downstream classification or comparison.

Usage:
    python src/remote_embedding_client.py \
      --model GenBio-PathFM \
      --remote-endpoint https://YOUR-NGROK-URL \
      --batch-size 16
"""

from __future__ import annotations

import argparse
import io
import shutil
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import urllib3
from tqdm import tqdm


PROJECT_ROOT = Path(__file__).resolve().parent.parent


def normalize_endpoint(base_url: str) -> str:
    return base_url.rstrip("/")


def remote_load_model(base_url: str, model_name: str, timeout_s: int, verify_ssl: bool) -> dict:
    resp = requests.post(
        f"{normalize_endpoint(base_url)}/load_model",
        json={"model_name": model_name, "cleanup_previous_cache": True},
        timeout=timeout_s,
        verify=verify_ssl,
    )
    resp.raise_for_status()
    return resp.json()


def remote_embed_batch(
    base_url: str,
    batch_paths: list[Path],
    timeout_s: int,
    max_retries: int,
    retry_sleep_s: float,
    verify_ssl: bool,
) -> np.ndarray:
    payloads = [(path.name, path.read_bytes()) for path in batch_paths]
    last_error: Exception | None = None
    for attempt in range(1, max_retries + 1):
        files = [("files", (name, payload, "image/png")) for name, payload in payloads]
        try:
            resp = requests.post(
                f"{normalize_endpoint(base_url)}/embed",
                files=files,
                timeout=timeout_s,
                verify=verify_ssl,
            )
            if resp.status_code in {502, 503, 504}:
                raise requests.HTTPError(
                    f"{resp.status_code} Server Error for embed batch",
                    response=resp,
                )
            resp.raise_for_status()
            return np.load(io.BytesIO(resp.content))
        except (requests.ConnectionError, requests.Timeout, requests.HTTPError) as exc:
            status = getattr(getattr(exc, "response", None), "status_code", None)
            retryable = status in {None, 502, 503, 504}
            last_error = exc
            if not retryable or attempt >= max_retries:
                break
            sleep_s = retry_sleep_s * attempt
            print(
                f"  [Retry] batch failed ({exc}); retrying in {sleep_s:.1f}s "
                f"[attempt {attempt}/{max_retries}]"
            )
            time.sleep(sleep_s)
    assert last_error is not None
    raise last_error


def resolve_tile_path(raw_path: str | Path, tiles_dir: Path) -> Path:
    path = Path(raw_path)
    candidates = [path] if path.is_absolute() else [
        tiles_dir / path,
        PROJECT_ROOT / path,
        tiles_dir.parent / path,
    ]
    for candidate in candidates:
        if candidate.exists():
            return candidate
    return candidates[0]


def safe_model_name(model_name: str) -> str:
    return model_name.replace("/", "_").replace(" ", "_")


def chunk_dir_for(embeds_dir: Path, donor: str, model_name: str) -> Path:
    return embeds_dir / "_chunks" / f"{donor}_{safe_model_name(model_name)}"


def chunk_path_for(chunk_dir: Path, start: int, end: int) -> Path:
    return chunk_dir / f"chunk_{start:06d}_{end:06d}.npy"


def valid_chunk(path: Path, expected_rows: int) -> bool:
    if not path.exists():
        return False
    try:
        arr = np.load(path, mmap_mode="r")
        return arr.ndim == 2 and arr.shape[0] == expected_rows
    except Exception:
        return False


def write_tile_metadata(
    embeds_dir: Path,
    donor: str,
    model_name: str,
    df_donor: pd.DataFrame,
) -> Path:
    tile_meta = df_donor.copy()
    if "embedding_row" not in tile_meta.columns:
        tile_meta.insert(0, "embedding_row", np.arange(len(tile_meta), dtype=int))
    out_path = embeds_dir / f"{donor}_{safe_model_name(model_name)}_tile_metadata.csv"
    tile_meta.to_csv(out_path, index=False)
    return out_path


def write_chunk_manifest(
    embeds_dir: Path,
    donor: str,
    model_name: str,
    chunk_files: list[Path],
) -> Path | None:
    rows: list[dict[str, int | str]] = []
    for path in sorted(chunk_files):
        parts = path.stem.split("_")
        if len(parts) != 3 or parts[0] != "chunk":
            continue
        row_start = int(parts[1])
        row_end = int(parts[2])
        arr = np.load(path, mmap_mode="r")
        rows.append(
            {
                "donor": donor,
                "model": model_name,
                "chunk_file": str(path.relative_to(embeds_dir)),
                "embedding_row_start": row_start,
                "embedding_row_end_exclusive": row_end,
                "n_rows": int(arr.shape[0]),
                "embedding_dim": int(arr.shape[1]),
            }
        )
    if not rows:
        return None

    manifest = pd.DataFrame(rows)
    chunk_dir = chunk_dir_for(embeds_dir, donor, model_name)
    chunk_dir.mkdir(parents=True, exist_ok=True)
    manifest.to_csv(chunk_dir / "manifest.csv", index=False)

    top_level_path = embeds_dir / f"{donor}_{safe_model_name(model_name)}_chunk_manifest.csv"
    manifest.to_csv(top_level_path, index=False)
    return top_level_path


def build_embedding_summary(
    embeds_dir: Path,
    donors: list[str],
    model_name: str,
    expected_counts: dict[str, int],
) -> pd.DataFrame:
    rows: list[dict[str, int | str]] = []
    model_tag = safe_model_name(model_name)
    for donor in donors:
        emb_file = embeds_dir / f"{donor}_{model_tag}_embeddings.npy"
        if not emb_file.exists():
            continue
        arr = np.load(emb_file, mmap_mode="r")
        rows.append(
            {
                "donor": donor,
                "n_tiles": int(arr.shape[0]),
                "embedding_dim": int(arr.shape[1]),
                "expected_n_tiles": int(expected_counts.get(donor, -1)),
                "matches_metadata": bool(expected_counts.get(donor) == arr.shape[0]),
            }
        )
    return pd.DataFrame(rows)


def write_combined_outputs(
    embeds_dir: Path,
    donors: list[str],
    model_name: str,
    combined_prefix: str,
) -> tuple[Path, Path]:
    model_tag = safe_model_name(model_name)
    arrays: list[np.ndarray] = []
    metadata_frames: list[pd.DataFrame] = []
    row_offset = 0

    for donor in donors:
        emb_file = embeds_dir / f"{donor}_{model_tag}_embeddings.npy"
        meta_file = embeds_dir / f"{donor}_{model_tag}_tile_metadata.csv"
        if not emb_file.exists() or not meta_file.exists():
            continue

        arr = np.load(emb_file, mmap_mode="r")
        donor_meta = pd.read_csv(meta_file)
        if len(arr) != len(donor_meta):
            raise RuntimeError(
                f"Cannot combine {donor}: embeddings have {len(arr)} rows but "
                f"metadata has {len(donor_meta)} rows."
            )

        arrays.append(np.asarray(arr))
        donor_meta = donor_meta.rename(columns={"embedding_row": "donor_embedding_row"})
        donor_meta.insert(0, "embedding_row", np.arange(row_offset, row_offset + len(donor_meta)))
        metadata_frames.append(donor_meta)
        row_offset += len(donor_meta)

    if not arrays:
        raise RuntimeError("No per-donor embeddings were available to combine.")

    combined_embeddings = np.concatenate(arrays, axis=0)
    combined_meta = pd.concat(metadata_frames, ignore_index=True)

    emb_out = embeds_dir / f"{combined_prefix}_{model_tag}_embeddings.npy"
    meta_out = embeds_dir / f"{combined_prefix}_{model_tag}_tile_metadata.csv"
    np.save(emb_out, combined_embeddings)
    combined_meta.to_csv(meta_out, index=False)
    return emb_out, meta_out


def main() -> None:
    parser = argparse.ArgumentParser(description="Remote embedding client for full-tissue tiles.")
    parser.add_argument("--tiles-dir", default=str(PROJECT_ROOT / "outputs/IPF_GSE250346/full_tissue_inference/tiles"), help="Directory containing metadata.csv and tile PNGs")
    parser.add_argument("--output-dir", default=str(PROJECT_ROOT / "outputs/IPF_GSE250346/full_tissue_inference/predictions"), help="Base output directory; embeddings are written under output-dir/embeddings")
    parser.add_argument("--model", required=True, help="Foundation model name to request from the remote endpoint")
    parser.add_argument("--remote-endpoint", required=True, help="FastAPI base URL (for example Colab + ngrok)")
    parser.add_argument("--samples", default=None, help="Comma-separated donor names")
    parser.add_argument("--batch-size", type=int, default=16, help="Number of PNGs to send per HTTP request")
    parser.add_argument("--remote-timeout-seconds", type=int, default=900, help="HTTP timeout for load/embed calls")
    parser.add_argument("--max-retries", type=int, default=8, help="Retries for transient remote embed failures")
    parser.add_argument("--retry-sleep-seconds", type=float, default=5.0, help="Base sleep before retry; multiplied by attempt number")
    parser.add_argument("--insecure-no-verify-ssl", action="store_true", help="Disable TLS certificate verification for the remote endpoint")
    parser.add_argument("--force", action="store_true", help="Overwrite existing per-donor embedding files")
    parser.add_argument(
        "--keep-chunks",
        action="store_true",
        help="Keep checkpoint chunk .npy files after final per-donor embeddings are written",
    )
    parser.add_argument(
        "--combined-prefix",
        default=None,
        help="Optional prefix for a combined all-selected-donors embedding .npy and metadata CSV",
    )
    args = parser.parse_args()
    verify_ssl = not args.insecure_no_verify_ssl
    if not verify_ssl:
        urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

    tiles_dir = Path(args.tiles_dir)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    embeds_dir = out_dir / "embeddings"
    embeds_dir.mkdir(parents=True, exist_ok=True)

    meta_path = tiles_dir / "metadata.csv"
    if not meta_path.exists():
        raise FileNotFoundError(f"Missing {meta_path}")

    df_meta = pd.read_csv(meta_path)
    if args.samples:
        wanted = [s.strip() for s in args.samples.split(",") if s.strip()]
        df_meta = df_meta[df_meta["donor"].isin(wanted)].copy()

    donors = df_meta["donor"].unique()
    if len(donors) == 0:
        print("No donors selected.")
        return
    total_tiles = len(df_meta)
    expected_counts = df_meta.groupby("donor").size().to_dict()

    print(f"Loading remote model {args.model} from {normalize_endpoint(args.remote_endpoint)}")
    info = remote_load_model(args.remote_endpoint, args.model, args.remote_timeout_seconds, verify_ssl)
    print(f"Remote model ready: {info.get('loaded_model', args.model)} on {info.get('device', 'unknown')}")

    tile_progress = tqdm(total=total_tiles, desc=f"{args.model} tiles", unit="tile")
    for donor in donors:
        print(f"\n--- Embedding donor: {donor} ---")
        df_donor = df_meta[df_meta["donor"] == donor].copy()
        df_donor.insert(0, "source_metadata_row", df_donor.index.to_numpy(dtype=int))
        df_donor = df_donor.reset_index(drop=True)
        write_tile_metadata(embeds_dir, donor, args.model, df_donor)
        img_paths = [resolve_tile_path(p, tiles_dir) for p in df_donor["filepath"]]

        missing_paths = [str(path) for path in img_paths if not path.exists()]
        if missing_paths:
            preview = "\n".join(f"    - {path}" for path in missing_paths[:10])
            extra = "" if len(missing_paths) <= 10 else f"\n    ... {len(missing_paths) - 10} more"
            raise FileNotFoundError(
                f"Missing {len(missing_paths)} tile files for {donor}.\n{preview}{extra}"
            )

        model_tag = safe_model_name(args.model)
        emb_file = embeds_dir / f"{donor}_{model_tag}_embeddings.npy"
        chunk_dir = chunk_dir_for(embeds_dir, donor, args.model)
        if emb_file.exists() and not args.force:
            existing = np.load(emb_file, mmap_mode="r")
            if len(existing) == len(df_donor):
                print(f"  Reusing existing embeddings: {emb_file.name}")
                existing_chunks = sorted(chunk_dir.glob("chunk_*.npy")) if chunk_dir.exists() else []
                write_chunk_manifest(embeds_dir, donor, args.model, existing_chunks)
                tile_progress.update(len(df_donor))
                continue
            print(f"  Existing embeddings row mismatch for {donor}; recomputing.")
        elif args.force:
            if emb_file.exists():
                emb_file.unlink()
            if chunk_dir.exists():
                shutil.rmtree(chunk_dir)

        chunk_dir.mkdir(parents=True, exist_ok=True)
        chunk_files: list[Path] = []
        for i in range(0, len(img_paths), args.batch_size):
            batch_paths = img_paths[i : i + args.batch_size]
            chunk_path = chunk_path_for(chunk_dir, i, i + len(batch_paths))
            if valid_chunk(chunk_path, len(batch_paths)):
                chunk_files.append(chunk_path)
                write_chunk_manifest(embeds_dir, donor, args.model, chunk_files)
                tile_progress.update(len(batch_paths))
                continue

            emb = remote_embed_batch(
                args.remote_endpoint,
                batch_paths,
                args.remote_timeout_seconds,
                args.max_retries,
                args.retry_sleep_seconds,
                verify_ssl,
            )
            if emb.shape[0] != len(batch_paths):
                raise RuntimeError(
                    f"Remote endpoint returned {emb.shape[0]} embeddings for {len(batch_paths)} tiles."
                )
            tmp_path = chunk_path.with_suffix(".tmp.npy")
            np.save(tmp_path, emb)
            tmp_path.replace(chunk_path)
            chunk_files.append(chunk_path)
            write_chunk_manifest(embeds_dir, donor, args.model, chunk_files)
            tile_progress.update(len(batch_paths))

        write_chunk_manifest(embeds_dir, donor, args.model, chunk_files)
        embeddings = np.concatenate([np.load(path) for path in chunk_files], axis=0)
        if len(embeddings) != len(df_donor):
            raise RuntimeError(
                f"Concatenated embeddings for {donor} have {len(embeddings)} rows; "
                f"expected {len(df_donor)}"
            )
        np.save(emb_file, embeddings)
        print(f"  Saved {embeddings.shape} -> {emb_file}")
        if not args.keep_chunks:
            shutil.rmtree(chunk_dir)

    tile_progress.close()
    summary_df = build_embedding_summary(embeds_dir, list(donors), args.model, expected_counts)
    if not summary_df.empty:
        summary_df.to_csv(out_dir / f"{safe_model_name(args.model)}_embedding_summary.csv", index=False)
    if args.combined_prefix:
        emb_out, meta_out = write_combined_outputs(embeds_dir, list(donors), args.model, args.combined_prefix)
        print(f"Combined embeddings saved: {emb_out}")
        print(f"Combined metadata saved: {meta_out}")
    print(f"\nDone. Embeddings saved under {embeds_dir}")


if __name__ == "__main__":
    main()
