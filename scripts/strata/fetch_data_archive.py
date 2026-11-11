#!/usr/bin/env python3
"""Download a chapter's data archive (STRATA or CENSUS) from Zenodo into data/archive/.

The archive ([Zenodo DOI pending]) holds the recorded results and the cohort
models that the figure, benchmark and cohort scripts read. Every downloaded file
is checked against the SHA-256 listed in the chapter's ``data_archive_manifest.json``
(``scripts/strata/`` or, with ``--chapter census``, ``scripts/census/``); a file that the manifest does not list, or whose checksum
differs, is refused. Existing files are never overwritten silently: a file that
is already present with the right checksum is kept, and one with a different
checksum stops the run unless ``--replace`` is given.

Usage::

    python scripts/strata/fetch_data_archive.py https://zenodo.org/records/<id>
    python scripts/strata/fetch_data_archive.py https://zenodo.org/records/<id> --extract
    python scripts/strata/fetch_data_archive.py https://zenodo.org/records/<id> --extract --chapter census

``--extract`` unpacks downloaded ``.zip`` / ``.tar.gz`` files into the folder
(``--dest``, default ``data/archive``), so that it can be passed to the figure
scripts as ``--data-root``, and then checks every unpacked member against the
size and SHA-256 that the manifest's ``members`` list gives for it.
``--verify-only`` repeats that member check on an unpacked folder.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
import sys
import tarfile
import urllib.request
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MANIFEST = HERE / "data_archive_manifest.json"
#: Each chapter's archive manifest; both archives unpack into the same folder.
MANIFESTS = {"strata": MANIFEST, "census": ROOT / "scripts/census/data_archive_manifest.json"}


def record_id(url: str) -> str:
    match = re.search(r"zenodo\.org/(?:records|record|api/records)/(\d+)", url)
    if not match:
        raise SystemExit(f"not a Zenodo record URL: {url}")
    return match.group(1)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def safe_extract(path: Path, dest: Path) -> None:
    """Unpack an archive, refusing members that would land outside ``dest``."""
    base = dest.resolve()
    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as z:
            names = z.namelist()
            if any(not (base / n).resolve().is_relative_to(base) for n in names):
                raise SystemExit(f"{path.name}: member outside the destination; refused")
            z.extractall(dest)
    elif path.name.endswith((".tar.gz", ".tgz", ".tar")):
        with tarfile.open(path) as t:
            t.extractall(dest, filter="data")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("record_url", help="Zenodo record URL, https://zenodo.org/records/<id>")
    ap.add_argument("--dest", type=Path, default=ROOT / "data/archive",
                    help="download folder (default: data/archive)")
    ap.add_argument("--chapter", choices=sorted(MANIFESTS), default="strata",
                    help="whose data archive: strata (default) or census")
    ap.add_argument("--manifest", type=Path, default=None,
                    help="JSON file mapping each archive file name to its SHA-256 "
                         "(default: the --chapter manifest)")
    ap.add_argument("--replace", action="store_true",
                    help="replace a present file whose checksum differs from the manifest")
    ap.add_argument("--extract", action="store_true", help="unpack downloaded archives")
    ap.add_argument("--verify-only", action="store_true",
                    help="only check the unpacked members in --dest against the manifest")
    args = ap.parse_args(argv)
    if args.manifest is None:
        args.manifest = MANIFESTS[args.chapter]

    manifest = json.loads(args.manifest.read_text())
    if args.verify_only:
        return verify_members(manifest, args.dest)
    expected = manifest.get("files", {})
    if not expected:
        raise SystemExit(f"{args.manifest} lists no files yet (the archive is not published); "
                         "nothing can be verified, so nothing is downloaded")
    api = f"https://zenodo.org/api/records/{record_id(args.record_url)}"
    with urllib.request.urlopen(api, timeout=60) as response:
        record = json.load(response)
    args.dest.mkdir(parents=True, exist_ok=True)
    for item in record.get("files", []):
        name = item["key"]
        if name not in expected:
            raise SystemExit(f"{name}: not listed in {args.manifest.name}; refused")
        target = args.dest / name
        if target.exists():
            if sha256(target) == expected[name]:
                print(f"{name}: present, checksum ok")
                continue
            if not args.replace:
                raise SystemExit(f"{name}: present with a different checksum; "
                                 "rerun with --replace to download it again")
        partial = target.with_name(target.name + ".part")
        with urllib.request.urlopen(item["links"]["self"], timeout=60) as response, \
                partial.open("wb") as out:
            shutil.copyfileobj(response, out)
        if sha256(partial) != expected[name]:
            partial.unlink()
            raise SystemExit(f"{name}: checksum differs from {args.manifest.name}; removed")
        partial.replace(target)
        print(f"{name}: downloaded, checksum ok")
        if args.extract:
            safe_extract(target, args.dest)
    return verify_members(manifest, args.dest) if args.extract else 0


def verify_members(manifest: dict, dest: Path) -> int:
    """Check every member the manifest lists that is present under ``dest``."""
    bad, present = [], 0
    for member in manifest.get("members", []):
        path = dest / member["path"]
        if not path.is_file():
            continue
        present += 1
        if path.stat().st_size != member["bytes"] or sha256(path) != member["sha256"]:
            bad.append(member["path"])
    print(f"members: {present} of {len(manifest.get('members', []))} present, "
          f"{len(bad)} differ from the manifest")
    for path in bad[:20]:
        print(f"  differs: {path}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
