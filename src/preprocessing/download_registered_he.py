"""Step 0 of the LungMAP Metaplasia Pipeline: download per-sample registered H&E.

The pathologist GeoJSON polygons are in the *per-sample registered H&E pixel
frame*, which is distributed per GSM as ``GSM{#}_{sample}_registered_HE.tif.gz``.
We need one of these TIFFs per annotated donor before tile extraction can run
correctly.

This script:

1. Decides which donors to fetch (``--cohort``: ``supervised`` [default] ⇒ only
   donors with polygons in ``LABEL_MAP``; ``all`` ⇒ every folder in
   ``SAMPLES``; or a comma-separated list of folder names via ``--samples``).
2. For each donor, probes GEO's FTP supplementary folder with HEAD requests
   to find the exact registered-H&E filename (TMA4 folders use ``MF/LF``
   while GEO filenames use ``MA/LA``; the map carries both candidates and we
   try them in order).
3. Downloads the ``.tif.gz`` into ``data/GSE250346/registered_tifs/`` with a
   progress bar, resuming if a partial file exists.
4. Decompresses the file to ``.tif`` and **deletes the ``.gz`` by default**
   (pass ``--keep-gz`` to keep both copies).
5. Emits a JSON manifest so tile extraction knows, for each donor, which
   local TIFF corresponds to that donor.

Usage
-----
    # Default: attempt all 45 donors, keep only the decompressed .tif.
    # 3 TMA5 donors (TILD028LA, TILD167LA, VUHD049) have no registered H&E
    # published on GEO and are reported as `action: "unavailable"` in the
    # manifest instead of probing blindly.
    python src/preprocessing/download_registered_he.py

    # Keep both .tif.gz and .tif (e.g. for reproducible archival).
    python src/preprocessing/download_registered_he.py --keep-gz

    # Restrict to donors whose polygons touch a supervised class
    # (equivalent to `all` on this cohort — every donor has ≥1 supervised label).
    python src/preprocessing/download_registered_he.py --cohort supervised

    # Grab a specific list
    python src/preprocessing/download_registered_he.py --samples VUILD96MA,VUILD107MA

    # Dry run: print URLs that would be used
    python src/preprocessing/download_registered_he.py --dry-run
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import shutil
import sys
from pathlib import Path
from typing import Iterable
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

from sample_gsm_map import (
    GEO_FTP_ROOT,
    SAMPLES,
    SAMPLES_WITHOUT_REGISTERED_HE,
    SampleEntry,
    by_folder,
)

try:
    from tqdm import tqdm
except ImportError:   
    def tqdm(it, **_):
        return it


PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = PROJECT_ROOT / "data" / "GSE250346"
ANNOTATION_DIR = DATA_DIR / "GSE250346_HE_annotations"
REGISTERED_DIR = DATA_DIR / "registered_tifs"
MANIFEST_PATH = REGISTERED_DIR / "download_manifest.json"


SUPERVISED_LABELS = {
    "small_airway", "large_airway",
    "normal_alveoli", "minimally_remodeled_alveoli",
    "fibrosis", "severe_fibrosis", "fibroblastic_focus",
    "remodeled_epithelium", "goblet_cell_metaplasia",
    "microscopic_honeycombing",
}


def _annotation_labels_for(folder: str) -> set[str]:
    entry = by_folder(folder)
    ann_dir = ANNOTATION_DIR / f"IPFTMA{entry.tma}_annotations" / folder
    if not ann_dir.is_dir():
        return set()
    labels = set()
    for gj in ann_dir.glob("*.geojson"):
        stem = gj.stem
        parts = stem.rsplit("_", 1)
        labels.add(parts[0] if len(parts) == 2 and parts[1].isdigit() else stem)
    return labels


def pick_cohort(cohort: str, samples_arg: str | None) -> list[SampleEntry]:
    if samples_arg:
        wanted = {s.strip() for s in samples_arg.split(",") if s.strip()}
        return [by_folder(w) for w in wanted]
    if cohort == "all":
        return list(SAMPLES)
    if cohort == "supervised":
        keep = []
        for s in SAMPLES:
            if _annotation_labels_for(s.folder) & SUPERVISED_LABELS:
                keep.append(s)
        return keep
    raise ValueError(f"Unknown --cohort={cohort!r}")


def _head_ok(url: str, timeout: float = 15.0) -> tuple[bool, int | None]:
    req = Request(url, method="HEAD")
    try:
        with urlopen(req, timeout=timeout) as resp:
            length = resp.headers.get("Content-Length")
            return True, int(length) if length else None
    except HTTPError as e:
        if e.code == 404:
            return False, None
        raise
    except URLError:
        return False, None


def _list_suppl_dir(entry: SampleEntry, timeout: float = 30.0) -> list[str]:
    """Scrape the GEO supplementary folder HTML listing to discover filenames.
    Returns entries matching ``.tif.gz`` OR ``.tiff.gz`` (both exist in GSE250346)."""
    base = f"{GEO_FTP_ROOT}/{entry.gsm_prefix_dir}/{entry.gsm}/suppl/"
    try:
        with urlopen(Request(base), timeout=timeout) as resp:
            html = resp.read().decode("utf-8", errors="ignore")
    except (HTTPError, URLError):
        return []
    return re.findall(r'href="([^"]+\.tiff?\.gz)"', html)


def resolve_url(entry: SampleEntry) -> tuple[str, str, str, int | None]:
    """Probe GEO to find the registered-HE TIFF filename that actually exists.

    Strategy:
      1. Try the explicit candidates carried on the SampleEntry (``.tif.gz``).
      2. Fall back to scraping the suppl/ directory and accept the first file
         whose name matches ``GSM{n}_*_registered_HE.tif(f?).gz``.

    Returns (filename_used, href_basename, url, content_length_bytes_if_known).
    """
    attempts = []
    for fname, url in entry.supplementary_urls():
        ok, size = _head_ok(url)
        href = url.rsplit("/", 1)[-1]
        attempts.append((fname, url, ok, size))
        if ok:
            return fname, href, url, size

    listed = _list_suppl_dir(entry)
    pat = re.compile(
        rf"^{entry.gsm}_(?P<name>.+)_registered_HE\.tiff?\.gz$"
    )
    for href in listed:
        m = pat.match(href)
        if not m:
            continue
        url = (f"{GEO_FTP_ROOT}/{entry.gsm_prefix_dir}/{entry.gsm}/suppl/{href}")
        ok, size = _head_ok(url)
        attempts.append((m.group("name"), url, ok, size))
        if ok:
            return m.group("name"), href, url, size

    msg = [f"No registered-HE TIFF found on GEO for {entry.folder} "
           f"({entry.gsm}). Probed:"]
    for fname, url, ok, _ in attempts:
        msg.append(f"  {'404' if not ok else 'OK '}  {url}")
    if listed:
        msg.append("  (suppl/ directory contains: " + ", ".join(listed) + ")")
    else:
        msg.append("  (suppl/ directory listing was empty / unparsable — "
                   "submitter may not have published a registered H&E for "
                   "this sample)")
    raise FileNotFoundError("\n".join(msg))


def download_with_progress(url: str, out_path: Path, total: int | None = None,
                           chunk: int = 1 << 20) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(out_path.suffix + ".part")
    req = Request(url)
    with urlopen(req) as resp, open(tmp, "wb") as f:
        if total is None:
            total = int(resp.headers.get("Content-Length") or 0) or None
        bar = tqdm(total=total, unit="B", unit_scale=True, desc=out_path.name)
        while True:
            block = resp.read(chunk)
            if not block:
                break
            f.write(block)
            bar.update(len(block))
        bar.close()
    tmp.rename(out_path)


def decompress_gz(gz_path: Path, out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(gz_path, "rb") as src, open(out_path, "wb") as dst:
        shutil.copyfileobj(src, dst, length=1 << 24)


def process_entry(
    entry: SampleEntry,
    *,
    decompress: bool = True,
    keep_gz: bool = False,
    dry_run: bool = False,
    force: bool = False,
) -> dict:
    """Download + decompress one sample, return its manifest record."""
    if entry.folder in SAMPLES_WITHOUT_REGISTERED_HE:
        return {
            "folder": entry.folder, "gsm": entry.gsm, "tma": entry.tma,
            "status": entry.status,
            "action": "unavailable",
            "reason": ("No registered H&E TIFF published on GEO for this "
                       "sample (verified via suppl/ directory listing)."),
        }
    fname, href, url, size = resolve_url(entry)
    gz_path = REGISTERED_DIR / href
    tif_path = REGISTERED_DIR / href[:-3]   

    record = {
        "folder": entry.folder, "gsm": entry.gsm, "tma": entry.tma,
        "status": entry.status, "filename_used": fname, "url": url,
        "gz_path": str(gz_path.relative_to(PROJECT_ROOT)),
        "tif_path": str(tif_path.relative_to(PROJECT_ROOT)),
        "gz_size_bytes": size,
    }

    if dry_run:
        record["action"] = "dry-run"
        return record

    if tif_path.exists() and not force:
        record["action"] = "already-decompressed"
    elif gz_path.exists() and not force:
        record["action"] = "already-downloaded"
        if decompress and not tif_path.exists():
            decompress_gz(gz_path, tif_path)
            record["action"] = "decompressed-existing-gz"
    else:
        download_with_progress(url, gz_path, total=size)
        record["action"] = "downloaded"
        if decompress:
            decompress_gz(gz_path, tif_path)
            record["action"] = "downloaded+decompressed"

    if tif_path.exists():
        record["tif_bytes"] = tif_path.stat().st_size
    if gz_path.exists() and not keep_gz:
        gz_path.unlink()
        record["gz_removed"] = True
    return record


def write_manifest(records: Iterable[dict]) -> None:
    data = {"samples": list(records)}
    REGISTERED_DIR.mkdir(parents=True, exist_ok=True)
    with open(MANIFEST_PATH, "w") as f:
        json.dump(data, f, indent=2)


def main():
    p = argparse.ArgumentParser(description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cohort", choices=("all", "supervised"), default="all",
                   help="Which donors to download. 'all' = every annotation "
                        "folder (default, 45 donors — 3 will be reported as "
                        "'unavailable' because no registered H&E exists on "
                        "GEO for them). 'supervised' = donors with ≥1 polygon "
                        "in a supervised-class label.")
    p.add_argument("--samples", default=None,
                   help="Comma-separated list of annotation folder names "
                        "(overrides --cohort).")
    p.add_argument("--no-decompress", action="store_true",
                   help="Keep .tif.gz only; skip decompression.")
    p.add_argument("--keep-gz", action="store_true",
                   help="Keep .tif.gz after successful decompression "
                        "(default: delete it to save ~500MB/sample).")
    p.add_argument("--dry-run", action="store_true",
                   help="Only print URLs that would be fetched.")
    p.add_argument("--force", action="store_true",
                   help="Re-download + re-decompress even if files exist.")
    args = p.parse_args()

    cohort = pick_cohort(args.cohort, args.samples)
    print(f"[info] cohort size: {len(cohort)} donors")
    print(f"[info] output dir: {REGISTERED_DIR.relative_to(PROJECT_ROOT)}")

    records = []
    for i, entry in enumerate(cohort, 1):
        try:
            print(f"\n[{i:>2}/{len(cohort)}] {entry.folder}  "
                  f"({entry.gsm}, TMA{entry.tma}, {entry.status})")
            rec = process_entry(
                entry,
                decompress=not args.no_decompress,
                keep_gz=args.keep_gz,
                dry_run=args.dry_run,
                force=args.force,
            )
            status = rec.get("action", "?")
            print(f"    -> {status}  {rec.get('tif_path') or rec.get('gz_path')}")
            records.append(rec)
        except Exception as e:
            print(f"    !! FAILED: {e}", file=sys.stderr)
            records.append({
                "folder": entry.folder, "gsm": entry.gsm,
                "error": str(e), "action": "failed",
            })

    write_manifest(records)
    ok = sum(1 for r in records if r.get("action", "").startswith(
        ("downloaded", "already", "decompressed")))
    na = sum(1 for r in records if r.get("action") == "unavailable")
    failed = sum(1 for r in records if r.get("action") == "failed")
    print(f"\n[done] {ok}/{len(records)} samples available locally"
          f"   (unavailable on GEO: {na}, other failures: {failed})")
    if na:
        names = [r["folder"] for r in records if r.get("action") == "unavailable"]
        print(f"[done] no registered HE on GEO for: {', '.join(names)}")
    print(f"[done] manifest: {MANIFEST_PATH.relative_to(PROJECT_ROOT)}")


if __name__ == "__main__":
    main()
