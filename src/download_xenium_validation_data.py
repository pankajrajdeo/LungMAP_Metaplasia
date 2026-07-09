"""Download Xenium molecular-validation assets for IPF and BPD.

This is intentionally tiered so the project can validate the highest-priority
IPF AER discovery without immediately pulling every large GEO asset.

Examples
--------
    # Focused IPF pilot: six novel-AER transcript files + IPF RDS + annotations.
    python src/download_xenium_validation_data.py --tier ipf-pilot

    # Representative IPF add-on for all 4 classes + all 10 source labels.
    python src/download_xenium_validation_data.py --tier ipf-representative

    # Full IPF four-class validation set for all tiled samples.
    python src/download_xenium_validation_data.py --tier ipf-full

    # BPD processed molecular package, excluding transcript/slide/RAW tars.
    python src/download_xenium_validation_data.py --tier bpd

    # BPD per-PDL sample transcript CSVs for gene-level validation.
    python src/download_xenium_validation_data.py --tier bpd-samples

    # Full slide-level Xenium Explorer outputs for BPD registration work.
    python src/download_xenium_validation_data.py --tier bpd-slides

    # See URLs and sizes without downloading.
    python src/download_xenium_validation_data.py --tier ipf-full --tier bpd --dry-run
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import tarfile
import time
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from html.parser import HTMLParser
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen

try:
    from tqdm import tqdm
except ImportError:
    def tqdm(it=None, **_):
        return it if it is not None else None

from preprocessing.sample_gsm_map import SAMPLES, SampleEntry, by_folder


PROJECT_ROOT = Path(__file__).resolve().parent.parent

IPF_DATA_DIR = PROJECT_ROOT / "data" / "GSE250346"
IPF_DOWNLOAD_DIR = IPF_DATA_DIR / "molecular_validation"
IPF_TRANSCRIPT_DIR = IPF_DOWNLOAD_DIR / "transcripts"

BPD_DATA_DIR = PROJECT_ROOT / "data" / "GSE297945"
BPD_DOWNLOAD_DIR = BPD_DATA_DIR / "molecular_validation"
BPD_TRANSCRIPT_DIR = BPD_DOWNLOAD_DIR / "transcripts"

IPF_FULL_METADATA = (
    PROJECT_ROOT
    / "outputs"
    / "IPF_GSE250346"
    / "full_tissue_inference"
    / "tiles"
    / "metadata.csv"
)

NCBI_GEO_SERIES_ROOT = "https://ftp.ncbi.nlm.nih.gov/geo/series"
NCBI_GEO_SAMPLES_ROOT = "https://ftp.ncbi.nlm.nih.gov/geo/samples"

IPF_SERIES_SUPPL = f"{NCBI_GEO_SERIES_ROOT}/GSE250nnn/GSE250346/suppl"
BPD_SERIES_SUPPL = f"{NCBI_GEO_SERIES_ROOT}/GSE297nnn/GSE297945/suppl"

IPF_PILOT_TRANSCRIPTS = (
    ("TILD113LA", "GSM8505452_TILD113LA_transcripts.csv.gz"),
    ("TILD117MA2", "GSM8505453_TILD117MA2_transcripts.csv.gz"),
    ("TILD130LA", "GSM8505454_TILD130LA_transcripts.csv.gz"),
    ("VUILD141MA", "GSM8505461_VUILD141MA_transcripts.csv.gz"),
    ("VUILD49LA", "GSM8505463_VUILD49LA_transcripts.csv.gz"),
    ("VUILD58MA", "GSM8505464_VUILD58MA_transcripts.csv.gz"),
)

IPF_REPRESENTATIVE_TRANSCRIPTS = (
    (
        "VUILD96MA",
        "GSM7990558_output-XETG00048__0003817__VUILD96MA__20230308__003730_transcripts.csv.gz",
    ),
    (
        "VUILD96LA",
        "GSM7990559_output-XETG00048__0003817__VUILD96LA__20230308__003730_transcripts.csv.gz",
    ),
    (
        "THD0008",
        "GSM7990532_output-XETG00048__0003392__THD0008__20230313__191400_transcripts.csv.gz",
    ),
    (
        "VUILD104MA2",
        "GSM7990544_output-XETG00048__0003789__VUILD104MA2__20230308__003731_transcripts.csv.gz",
    ),
    ("TILD111LA", "GSM8505451_TILD111LA_transcripts.csv.gz"),
    (
        "TILD175",
        "GSM7990536_output-XETG00048__0003400__TILD175MA__20230313__191400_transcripts.csv.gz",
    ),
)

IPF_SERIES_ASSETS = (
    "GSE250346_HE_annotations.tar.gz",
    "GSE250346_Seurat_GSE250346_CORRECTED_SEE_RDS_README_082024.rds",
)

BPD_LIGHT_ASSETS = (
    "GSE297945_final_complete_cniches_tniches_allsamples_2025_05_26.rds",
    "GSE297945_lasso_files.tar.gz",
)

BPD_SAMPLE_TRANSCRIPTS = (
    ("GSM9002269", "PDL001_slide1"),
    ("GSM9002270", "PDL002_slide1"),
    ("GSM9002271", "PDL003_slide1"),
    ("GSM9002272", "PDL004_slide1"),
    ("GSM9002273", "PDL006_slide1"),
    ("GSM9002274", "PDL005_slide1"),
    ("GSM9002275", "PDL007_slide1"),
    ("GSM9002276", "PDL008_slide1"),
    ("GSM9002277", "PDL009_slide1"),
    ("GSM9002278", "PDL014_slide1"),
    ("GSM9002279", "PDL010_slide1"),
    ("GSM9002280", "PDL011_slide1"),
    ("GSM9002281", "PDL016_slide1"),
    ("GSM9002282", "PDL015_slide1"),
    ("GSM9002283", "PDL012_slide1"),
    ("GSM9002284", "PDL013_slide1"),
    ("GSM9002285", "PDL017_slide1"),
    ("GSM9002286", "PDL001_slide2"),
    ("GSM9002287", "PDL002_slide2"),
    ("GSM9002288", "PDL003_slide2"),
    ("GSM9002289", "PDL004_slide2"),
    ("GSM9002290", "PDL006_slide2"),
    ("GSM9002291", "PDL005_slide2"),
    ("GSM9002292", "PDL007_slide2"),
    ("GSM9002293", "PDL008_slide2"),
    ("GSM9002294", "PDL009_slide2"),
    ("GSM9002295", "PDL014_slide2"),
    ("GSM9002296", "PDL010_slide2"),
    ("GSM9002297", "PDL011_slide2"),
    ("GSM9002298", "PDL016_slide2"),
    ("GSM9002299", "PDL015_slide2"),
    ("GSM9002300", "PDL012_slide2"),
    ("GSM9002301", "PDL013_slide2"),
    ("GSM9002302", "PDL017_slide2"),
)

BPD_SLIDE_OUTPUT_ASSETS = (
    "GSE297945_M-Goliath-B1_slide1_xenium_output.tar.gz",
    "GSE297945_M-Goliath-A1_slide2_xenium_output.tar.gz",
)

BPD_RAW_ASSET = "GSE297945_RAW.tar"


@dataclass(frozen=True)
class Asset:
    cohort: str
    asset_id: str
    url: str
    out_path: Path
    note: str
    size_bytes: int | None = None

    def manifest_record(self, action: str, error: str | None = None) -> dict:
        record = asdict(self)
        record["out_path"] = str(self.out_path.relative_to(PROJECT_ROOT))
        record["action"] = action
        if error:
            record["error"] = error
        if self.out_path.exists():
            record["local_size_bytes"] = self.out_path.stat().st_size
        return record


class LinkParser(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.links: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag != "a":
            return
        href = dict(attrs).get("href")
        if href:
            self.links.append(href)


def human_bytes(n: int | None) -> str:
    if n is None:
        return "unknown"
    value = float(n)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if value < 1024 or unit == "TB":
            return f"{value:.1f} {unit}"
        value /= 1024
    return f"{n} B"


def geo_sample_bucket(gsm: str) -> str:
    number = int(gsm.replace("GSM", ""))
    return f"GSM{str((number // 1000) * 1000)[:-3]}nnn"


def sample_suppl_base(gsm: str) -> str:
    return f"{NCBI_GEO_SAMPLES_ROOT}/{geo_sample_bucket(gsm)}/{gsm}/suppl"


def url_for_filename(base: str, filename: str) -> str:
    return f"{base}/{quote(filename)}"


def head_size(url: str, timeout: float = 30.0) -> int | None:
    req = Request(url, method="HEAD")
    with urlopen(req, timeout=timeout) as resp:
        length = resp.headers.get("Content-Length")
        return int(length) if length else None


def list_links(base_url: str, timeout: float = 30.0) -> list[str]:
    with urlopen(Request(base_url), timeout=timeout) as resp:
        html = resp.read().decode("utf-8", errors="replace")
    parser = LinkParser()
    parser.feed(html)
    return parser.links


def resolve_size(asset: Asset) -> Asset:
    try:
        size = head_size(asset.url)
    except (HTTPError, URLError, TimeoutError) as exc:
        raise RuntimeError(f"Could not probe {asset.url}: {exc}") from exc
    return Asset(
        cohort=asset.cohort,
        asset_id=asset.asset_id,
        url=asset.url,
        out_path=asset.out_path,
        note=asset.note,
        size_bytes=size,
    )


def resolve_ipf_transcript(entry: SampleEntry, exact_filename: str | None = None) -> Asset:
    base = sample_suppl_base(entry.gsm)
    if exact_filename:
        url = url_for_filename(base, exact_filename)
        return resolve_size(Asset(
            cohort="IPF_GSE250346",
            asset_id=f"{entry.folder}:transcripts",
            url=url,
            out_path=IPF_TRANSCRIPT_DIR / exact_filename,
            note="Per-sample Xenium transcripts for IPF tile validation.",
        ))

    links = list_links(base)
    candidates = [
        href
        for href in links
        if href.startswith(entry.gsm) and href.endswith("_transcripts.csv.gz")
    ]
    if not candidates:
        raise FileNotFoundError(f"No transcript CSV found in {base}")

    aliases = tuple(dict.fromkeys((entry.folder, *entry.candidate_filenames)))

    def score(filename: str) -> tuple[int, int, str]:
        alias_hit = max((len(alias) for alias in aliases if alias in filename), default=0)
        output_penalty = 0 if "output-XETG" not in filename else 1
        return (-alias_hit, output_penalty, filename)

    filename = sorted(candidates, key=score)[0]
    return resolve_ipf_transcript(entry, filename)


def ipf_series_asset(filename: str) -> Asset:
    return resolve_size(Asset(
        cohort="IPF_GSE250346",
        asset_id=filename,
        url=url_for_filename(IPF_SERIES_SUPPL, filename),
        out_path=IPF_DOWNLOAD_DIR / filename,
        note="IPF series-level molecular validation asset.",
    ))


def bpd_series_asset(filename: str) -> Asset:
    return resolve_size(Asset(
        cohort="BPD_GSE297945",
        asset_id=filename,
        url=url_for_filename(BPD_SERIES_SUPPL, filename),
        out_path=BPD_DOWNLOAD_DIR / filename,
        note="BPD series-level molecular validation asset.",
    ))


def bpd_sample_transcript_asset(gsm: str, sample: str) -> Asset:
    filename = f"{gsm}_{sample}_transcripts.csv.gz"
    return resolve_size(Asset(
        cohort="BPD_GSE297945",
        asset_id=f"{sample}:transcripts",
        url=url_for_filename(sample_suppl_base(gsm), filename),
        out_path=BPD_TRANSCRIPT_DIR / filename,
        note="Per-PDL/sample Xenium transcripts for BPD tile validation.",
    ))


def tiled_ipf_entries() -> list[SampleEntry]:
    if not IPF_FULL_METADATA.exists():
        raise FileNotFoundError(
            f"Missing IPF metadata: {IPF_FULL_METADATA.relative_to(PROJECT_ROOT)}"
        )
    import csv

    donors: set[str] = set()
    with open(IPF_FULL_METADATA, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            donors.add(row["donor"])
    return [by_folder(donor) for donor in sorted(donors)]


def build_assets(tiers: list[str]) -> list[Asset]:
    assets: list[Asset] = []

    if "ipf-pilot" in tiers:
        for donor, filename in IPF_PILOT_TRANSCRIPTS:
            assets.append(resolve_ipf_transcript(by_folder(donor), filename))
        assets.extend(ipf_series_asset(filename) for filename in IPF_SERIES_ASSETS)

    if "ipf-representative" in tiers:
        for donor, filename in IPF_REPRESENTATIVE_TRANSCRIPTS:
            assets.append(resolve_ipf_transcript(by_folder(donor), filename))

    if "ipf-full" in tiers:
        for entry in tiled_ipf_entries():
            assets.append(resolve_ipf_transcript(entry))
        assets.extend(ipf_series_asset(filename) for filename in IPF_SERIES_ASSETS)

    if "bpd" in tiers:
        assets.extend(bpd_series_asset(filename) for filename in BPD_LIGHT_ASSETS)

    if "bpd-samples" in tiers:
        for gsm, sample in BPD_SAMPLE_TRANSCRIPTS:
            assets.append(bpd_sample_transcript_asset(gsm, sample))

    if "bpd-slides" in tiers:
        assets.extend(bpd_series_asset(filename) for filename in BPD_SLIDE_OUTPUT_ASSETS)

    if "bpd-raw" in tiers:
        assets.append(bpd_series_asset(BPD_RAW_ASSET))

    deduped: dict[Path, Asset] = {}
    for asset in assets:
        deduped[asset.out_path] = asset
    return list(deduped.values())


def download_asset(asset: Asset, *, force: bool = False, chunk_size: int = 1 << 20) -> str:
    asset.out_path.parent.mkdir(parents=True, exist_ok=True)
    if asset.out_path.exists() and not force:
        if asset.size_bytes is None or asset.out_path.stat().st_size == asset.size_bytes:
            return "already-present"

    tmp_path = asset.out_path.with_name(asset.out_path.name + ".part")
    if tmp_path.exists():
        tmp_path.unlink()

    with urlopen(Request(asset.url)) as resp, open(tmp_path, "wb") as f:
        total = asset.size_bytes or int(resp.headers.get("Content-Length") or 0) or None
        bar = tqdm(total=total, unit="B", unit_scale=True, desc=asset.out_path.name)
        while True:
            block = resp.read(chunk_size)
            if not block:
                break
            f.write(block)
            if bar is not None:
                bar.update(len(block))
        if bar is not None:
            bar.close()
    tmp_path.rename(asset.out_path)
    return "downloaded"


def safe_extract_tar(tar_path: Path, dest_dir: Path, *, force: bool = False) -> dict:
    extracted = 0
    skipped = 0
    dest_dir = dest_dir.resolve()

    with tarfile.open(tar_path, "r:*") as tf:
        for member in tf.getmembers():
            target = (dest_dir / member.name).resolve()
            if not str(target).startswith(str(dest_dir)):
                raise RuntimeError(f"Unsafe tar member path: {member.name}")
            if target.exists() and not force:
                skipped += 1
                continue
            tf.extract(member, dest_dir)
            extracted += 1

    cell_csv = IPF_DATA_DIR / "GSE250346_HE_annotations" / "cells_partitioned_by_annotation.csv"
    return {
        "tar": str(tar_path.relative_to(PROJECT_ROOT)),
        "destination": str(dest_dir.relative_to(PROJECT_ROOT)),
        "extracted_members": extracted,
        "skipped_existing_members": skipped,
        "cells_partitioned_by_annotation_exists": cell_csv.exists(),
        "cells_partitioned_by_annotation_path": (
            str(cell_csv.relative_to(PROJECT_ROOT)) if cell_csv.exists() else None
        ),
    }


def write_manifest(records: list[dict], extraction_records: list[dict], tiers: list[str]) -> Path:
    manifest_dir = PROJECT_ROOT / "data" / "download_manifests"
    manifest_dir.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    path = manifest_dir / f"xenium_validation_downloads_{stamp}.json"
    payload = {
        "created_utc": stamp,
        "tiers": tiers,
        "records": records,
        "extractions": extraction_records,
    }
    with open(path, "w") as f:
        json.dump(payload, f, indent=2)
    return path


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--tier",
        action="append",
        choices=(
            "ipf-pilot",
            "ipf-representative",
            "ipf-full",
            "bpd",
            "bpd-samples",
            "bpd-slides",
            "bpd-raw",
        ),
        default=None,
        help=("Download tier. Repeat to combine tiers. Default: ipf-pilot. "
              "Use ipf-representative for the six-sample IPF raw-transcript "
              "add-on covering all four collapsed classes and all ten source "
              "pathologist labels. Use bpd for processed RDS+lasso only, "
              "bpd-samples for the 34 per-PDL transcript CSVs, and "
              "bpd-slides/bpd-raw only when those much larger archives are "
              "specifically needed."),
    )
    p.add_argument(
        "--dry-run",
        action="store_true",
        help="Resolve URLs and sizes, but do not download files.",
    )
    p.add_argument(
        "--force",
        action="store_true",
        help="Re-download files even when a matching local file exists.",
    )
    p.add_argument(
        "--no-extract-ipf-annotations",
        action="store_true",
        help="Do not extract GSE250346_HE_annotations.tar.gz after download.",
    )
    return p.parse_args()


def main() -> int:
    args = parse_args()
    tiers = args.tier or ["ipf-pilot"]

    print(f"[info] selected tiers: {', '.join(tiers)}")
    print("[info] resolving GEO URLs and sizes...")
    assets = build_assets(tiers)

    total_size = sum(asset.size_bytes or 0 for asset in assets)
    print(f"[info] assets: {len(assets)}")
    print(f"[info] known total size: {human_bytes(total_size)}")
    for asset in assets:
        rel = asset.out_path.relative_to(PROJECT_ROOT)
        print(f"  - {human_bytes(asset.size_bytes):>10}  {rel}")

    records: list[dict] = []
    extraction_records: list[dict] = []
    if args.dry_run:
        for asset in assets:
            records.append(asset.manifest_record("dry-run"))
        manifest = write_manifest(records, extraction_records, tiers)
        print(f"[done] dry run manifest: {manifest.relative_to(PROJECT_ROOT)}")
        return 0

    for i, asset in enumerate(assets, 1):
        print(f"\n[{i}/{len(assets)}] {asset.asset_id}")
        print(f"    -> {asset.out_path.relative_to(PROJECT_ROOT)}")
        try:
            action = download_asset(asset, force=args.force)
            print(f"    {action} ({human_bytes(asset.out_path.stat().st_size)})")
            records.append(asset.manifest_record(action))
        except Exception as exc:
            print(f"    FAILED: {exc}", file=sys.stderr)
            records.append(asset.manifest_record("failed", str(exc)))

    should_extract_ipf_annotations = any(tier in {"ipf-pilot", "ipf-full"} for tier in tiers)
    if should_extract_ipf_annotations and not args.no_extract_ipf_annotations:
        he_tar = IPF_DOWNLOAD_DIR / "GSE250346_HE_annotations.tar.gz"
        if he_tar.exists():
            print("\n[extract] GSE250346_HE_annotations.tar.gz")
            extraction = safe_extract_tar(he_tar, IPF_DATA_DIR, force=args.force)
            extraction_records.append(extraction)
            print(
                "    extracted={extracted_members}, skipped_existing={skipped_existing_members}, "
                "cells_csv={cells_partitioned_by_annotation_exists}".format(**extraction)
            )

    manifest = write_manifest(records, extraction_records, tiers)
    failures = [r for r in records if r.get("action") == "failed"]
    print(f"\n[done] manifest: {manifest.relative_to(PROJECT_ROOT)}")
    if failures:
        print(f"[done] failures: {len(failures)}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
