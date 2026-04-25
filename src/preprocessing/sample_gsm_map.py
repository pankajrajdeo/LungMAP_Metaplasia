"""Canonical sample <-> GSM <-> registered-H&E filename mapping for GSE250346.

The pathologist GeoJSON annotations in
``data/GSE250346/GSE250346_HE_annotations/IPFTMA{n}_annotations/<donor>/``
are drawn in the *per-sample registered H&E pixel frame*. That frame lives in
the GEO file ``GSM{#}_{sample}_registered_HE.tif.gz`` (one per donor).

This module provides:

* ``SAMPLES``: list of ``SampleEntry`` records — one per pathologist-annotated
  donor folder on disk (45 total across the 5 TMAs).
* ``by_folder(name)``: look up a single entry by annotation folder name.
* ``supplementary_url(entry, name)``: build the GEO FTP URL for a given
  filename (we use this to try a small list of candidate filenames per GSM,
  because TMA4 folders use ``MF/LF`` while GEO filenames use ``MA/LA``).

The mapping is derived by hand from ``data/GSE250346/geo.txt`` (sample list)
and verified against the annotation directory listing on disk.

Sources of truth:
    - ``geo.txt`` lines 68-113       (GSM IDs + sample titles)
    - GEO update May 2025 (``RDS_README.txt``): TILD117 split into MA1/MA2.
    - Actual folder names under ``GSE250346_HE_annotations/`` (``MF/LF`` on
      TMA4 is a known naming mismatch that code must bridge).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path


GEO_FTP_ROOT = "https://ftp.ncbi.nlm.nih.gov/geo/samples"


SAMPLES_WITHOUT_REGISTERED_HE = frozenset({
    "TILD028LA",
    "TILD167LA",
    "VUHD049",
})


@dataclass(frozen=True)
class SampleEntry:
    folder: str                       
    gsm: str                          
    tma: int                          
    status: str                       
    replicate: str | None             
    candidate_filenames: tuple[str, ...] = field(default_factory=tuple)

    @property
    def has_registered_he(self) -> bool:
        """False for the three TMA5 donors whose registered TIFF is not on GEO."""
        return self.folder not in SAMPLES_WITHOUT_REGISTERED_HE

    @property
    def subject_id(self) -> str:
        """Biological subject ID for leakage-safe train/test grouping."""
        return subject_id_for_folder(self.folder)

    @property
    def gsm_prefix_dir(self) -> str:
        """GEO groups GSMs into buckets of 1000: GSM7990nnn / GSM8505nnn."""
        n = int(self.gsm.replace("GSM", ""))
        bucket = (n // 1000) * 1000
        return f"GSM{bucket // 1000:d}nnn" if False else f"GSM{bucket}".replace(
            "GSM", "GSM"
        )[: -3] + "nnn"

    def supplementary_urls(self) -> list[tuple[str, str]]:
        """Return candidate (filename, url) pairs to try in order."""
        out = []
        for fname in self.candidate_filenames:
            url = (
                f"{GEO_FTP_ROOT}/{self.gsm_prefix_dir}/{self.gsm}/suppl/"
                f"{self.gsm}_{fname}_registered_HE.tif.gz"
            )
            out.append((fname, url))
        return out


def _entry(folder, gsm, tma, status, rep=None, aliases=()):
    names = (folder, *aliases)
    return SampleEntry(
        folder=folder, gsm=gsm, tma=tma, status=status, replicate=rep,
        candidate_filenames=tuple(dict.fromkeys(names)),   
    )


SAMPLES: list[SampleEntry] = [
    _entry("VUHD116A",    "GSM7990540", 1, "control"),
    _entry("VUHD116B",    "GSM7990541", 1, "control"),
    _entry("VUILD102LA",  "GSM7990543", 1, "less"),
    _entry("VUILD102MA",  "GSM7990542", 1, "more"),
    _entry("VUILD107MA",  "GSM7990549", 1, "more"),
    _entry("VUILD96LA",   "GSM7990559", 1, "less"),
    _entry("VUILD96MA",   "GSM7990558", 1, "more"),

    _entry("VUHD069",     "GSM7990537", 2, "control"),
    _entry("VUHD095",     "GSM7990538", 2, "control"),
    _entry("VUHD113",     "GSM7990539", 2, "control"),
    _entry("VUILD104MA1", "GSM7990545", 2, "more", "1"),
    _entry("VUILD104MA2", "GSM7990544", 2, "more", "2"),
    _entry("VUILD105MA1", "GSM7990547", 2, "more", "1"),
    _entry("VUILD105MA2", "GSM7990546", 2, "more", "2"),
    _entry("VUILD48LA1",  "GSM7990553", 2, "less", "1"),
    _entry("VUILD48LA2",  "GSM7990552", 2, "less", "2"),

    _entry("THD0008",     "GSM7990532", 3, "control"),
    _entry("VUILD106MA",  "GSM7990548", 3, "more"),
    _entry("VUILD110LA",  "GSM7990550", 3, "less", aliases=("VUILD110",)),
    _entry("VUILD115MA",  "GSM7990551", 3, "more", aliases=("VUILD115",)),

    _entry("THD0011",     "GSM7990533", 4, "control"),
    _entry("TILD117MF",   "GSM7990534", 4, "more", aliases=(
        "TILD117MA1", "TILD117MA")),
    _entry("TILD117LF",   "GSM7990535", 4, "less", aliases=(
        "TILD117LA",)),
    _entry("TILD175",     "GSM7990536", 4, "more", aliases=(
        "TILD175MA",)),
    _entry("VUILD78LF",   "GSM7990555", 4, "less", aliases=(
        "VUILD78LA",)),
    _entry("VUILD78MF",   "GSM7990554", 4, "more", aliases=(
        "VUILD78MA",)),
    _entry("VUILD91LF",   "GSM7990557", 4, "less", aliases=(
        "VUILD91LA",)),
    _entry("VUILD91MF",   "GSM7990556", 4, "more", aliases=(
        "VUILD91MA",)),

    _entry("TILD028LA",   "GSM8505448", 5, "less"),
    _entry("TILD049MA",   "GSM8505449", 5, "more"),
    _entry("TILD080LA",   "GSM8505450", 5, "less"),
    _entry("TILD111LA",   "GSM8505451", 5, "less"),
    _entry("TILD113LA",   "GSM8505452", 5, "less"),
    _entry("TILD117MA2",  "GSM8505453", 5, "more", "2"),
    _entry("TILD130LA",   "GSM8505454", 5, "less"),
    _entry("TILD167LA",   "GSM8505455", 5, "less"),
    _entry("TILD299MA",   "GSM8505456", 5, "more"),
    _entry("TILD315MA",   "GSM8505457", 5, "more"),
    _entry("VUHD038",     "GSM8505458", 5, "control"),
    _entry("VUHD049",     "GSM8505459", 5, "control"),
    _entry("VUHD090",     "GSM8505460", 5, "control"),
    _entry("VUILD141MA",  "GSM8505461", 5, "more"),
    _entry("VUILD142MA",  "GSM8505462", 5, "more"),
    _entry("VUILD49LA",   "GSM8505463", 5, "less"),
    _entry("VUILD58MA",   "GSM8505464", 5, "more"),
]


def by_folder(folder: str) -> SampleEntry:
    for s in SAMPLES:
        if s.folder == folder:
            return s
    raise KeyError(f"No sample entry for folder {folder!r}")


def subject_id_for_folder(folder: str) -> str:
    """Collapse sample/core folder names to biological subjects.

    IPF folders can represent multiple cores from one subject, such as
    ``VUILD102LA`` / ``VUILD102MA`` or ``TILD117MF`` / ``TILD117LF`` /
    ``TILD117MA2``. Healthy donors can also have lettered replicates, e.g.
    ``VUHD116A`` / ``VUHD116B``. Classifier splits should group these together.
    """
    if folder.startswith(("VUILD", "TILD")):
        return re.sub(r"(MA|LA|MF|LF)(\d*)$", "", folder)
    if folder.startswith("VUHD"):
        return re.sub(r"^(VUHD\d+)[A-Z]$", r"\1", folder)
    return folder


def local_registered_he_path(
    folder: str, root: Path, filename: str | None = None
) -> Path:
    """Conventional local path after download+decompress."""
    entry = by_folder(folder)
    name = filename or entry.folder
    return root / f"{entry.gsm}_{name}_registered_HE.tif"


def validate_against_disk(annotation_root: Path) -> list[str]:
    """Return annotation folders that are present on disk but not in SAMPLES
    (so we can catch drift when the cohort changes)."""
    expected = {s.folder for s in SAMPLES}
    on_disk = set()
    for tma_dir in sorted(annotation_root.glob("IPFTMA*_annotations")):
        for donor in tma_dir.iterdir():
            if donor.is_dir() and not donor.name.startswith("."):
                on_disk.add(donor.name)
    missing_from_map = sorted(on_disk - expected)
    missing_from_disk = sorted(expected - on_disk)
    lines = []
    if missing_from_map:
        lines.append("Folders on disk not in SAMPLES map:")
        lines += [f"  {x}" for x in missing_from_map]
    if missing_from_disk:
        lines.append("Folders in SAMPLES map not on disk:")
        lines += [f"  {x}" for x in missing_from_disk]
    return lines


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--annotation-root", type=Path, default=Path(
        "data/GSE250346/GSE250346_HE_annotations"))
    p.add_argument("--show", action="store_true",
                   help="Print the full (folder, GSM, filename candidates) table.")
    args = p.parse_args()

    if args.show:
        print(f"{'folder':15s}  {'subject':12s}  {'GSM':12s}  TMA  status    candidates")
        print("-" * 86)
        for s in SAMPLES:
            cands = ",".join(s.candidate_filenames)
            print(f"{s.folder:15s}  {s.subject_id:12s}  {s.gsm:12s}  {s.tma:3d}  "
                  f"{s.status:8s}  {cands}")
        print()
        print(f"Total: {len(SAMPLES)} samples, "
              f"{len({s.subject_id for s in SAMPLES})} subjects")

    print("Consistency check vs annotation directory:")
    drift = validate_against_disk(args.annotation_root)
    if drift:
        for line in drift:
            print(f"  {line}")
    else:
        print("  OK — SAMPLES map matches annotation folders 1:1")
