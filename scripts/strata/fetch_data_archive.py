#!/usr/bin/env python3
"""Download a chapter's data archive (STRATA or CENSUS) from Zenodo into data/archive/.

STRATA's data files are in the Zenodo record *STRATA: explicit formulation
and efficient solver model construction for genome-scale metabolic modelling
(software and reproducibility materials)*, DOI 10.5281/zenodo.24800068
(https://zenodo.org/records/24800068), which the manifest names, so no URL is
needed. That record also holds the source archive of release v0.2.0,
REPRODUCE.md and SHA256SUMS; this script downloads only the data files the
manifest lists (the recorded results, the cohort models and the historical
code states that the figure, benchmark and cohort scripts read).

CENSUS's data files are in the Zenodo record *CENSUS: Identifying reactions
across alternative minimal and near-minimal metabolic networks (software and
reproducibility materials)*, DOI 10.5281/zenodo.24893663
(https://zenodo.org/records/24893663), which
``scripts/census/data_archive_manifest.json`` names: ``--chapter census``
downloads its data and support files, but not the source archive of release
v0.3.0, REPRODUCE.md and SHA256SUMS, and not the optional proof archive (see
below).

Each manifest's ``record`` block gives the record page (``url``) and the
download URL of a file (``file_url``); the files are downloaded from there.

Every downloaded file is checked against the SHA-256 listed in the chapter's
``data_archive_manifest.json`` (``scripts/strata/`` or, with ``--chapter census``,
``scripts/census/``); a file of the record that the manifest does not know,
or whose checksum differs, is refused. Existing files are never overwritten
silently: a file that is already present with the right checksum is kept, and
one with a different checksum stops the run unless ``--replace`` is given.
Before the record is public, Zenodo answers with an error and nothing is
downloaded.

Usage::

    python scripts/strata/fetch_data_archive.py
    python scripts/strata/fetch_data_archive.py --extract
    python scripts/strata/fetch_data_archive.py --chapter census --extract
    python scripts/strata/fetch_data_archive.py --chapter census --extract --include census_proof_artifacts.tar.gz

``--extract`` unpacks downloaded ``.zip`` / ``.tar.gz`` files into the folder
(``--dest``, default ``data/archive``), so that it can be passed to the figure
scripts as ``--data-root``, and then checks every unpacked member against the
size and SHA-256 that the manifest's ``members`` list gives for it.
``--verify-only`` repeats that member check on an unpacked folder. Both fail
(exit status 1) when a listed member is missing or differs. Archives that are
already present with the right checksum are unpacked again by ``--extract``;
when every listed file is present, Zenodo is not contacted.

A manifest may mark large files as optional (``optional_files``, file name ->
what it holds): they are downloaded only when asked for, by name with
``--include NAME`` or all of them with ``--all`` (for CENSUS, the proof
archive census_proof_artifacts.tar.gz, 6.8 GB).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
import sys
import tarfile
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MANIFEST = HERE / "data_archive_manifest.json"
#: Each chapter's archive manifest; both archives unpack into the same folder.
MANIFESTS = {"strata": MANIFEST, "census": ROOT / "scripts/census/data_archive_manifest.json"}
#: Download URL of one file of a published Zenodo record, for a record URL given
#: on the command line; the manifest's record block gives its own (``file_url``).
FILE_URL = "https://zenodo.org/records/{id}/files/{name}?download=1"


def digest_of(entry) -> str:
    """SHA-256 of a manifest 'files' entry: a digest, or {"sha256": ..., "bytes": ...}."""
    return entry if isinstance(entry, str) else entry["sha256"]


def has_digest(path: Path, entry) -> bool:
    """Is ``path`` a file with the size (when the entry gives one) and SHA-256 of ``entry``?"""
    if not path.is_file():
        return False
    if isinstance(entry, dict) and "bytes" in entry and path.stat().st_size != entry["bytes"]:
        return False
    return sha256(path) == digest_of(entry)


def file_url(rid: str, record: dict, name: str) -> str:
    """Download URL of ``name``: the record block's ``file_url`` for its own record."""
    template = record.get("file_url") if str(record.get("id")) == rid else None
    return (template or FILE_URL).format(id=rid, name=urllib.parse.quote(name))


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


def open_url(url: str, what: str):
    """``urlopen`` that turns an HTTP or network error into a refusal."""
    try:
        return urllib.request.urlopen(url, timeout=60)
    except urllib.error.HTTPError as exc:
        raise SystemExit(f"{what}: Zenodo answered {exc.code} {exc.reason} for {url}; the "
                         "record is not published yet, or the URL is wrong. Nothing more "
                         "is downloaded.") from None
    except urllib.error.URLError as exc:
        raise SystemExit(f"{what}: Zenodo could not be reached ({exc.reason}); "
                         "nothing more is downloaded") from None


def record_files(record: dict) -> list[str]:
    """File names of a Zenodo record, from its API answer (a list or 'entries')."""
    files = record.get("files") or []
    if isinstance(files, dict):
        files = files.get("entries") or []
        if isinstance(files, dict):
            files = list(files.values())
    return [f.get("key") or f.get("filename") for f in files if isinstance(f, dict)]


def resolve_record(url: str | None, manifest: dict, chapter: str) -> tuple[str, dict]:
    """The record id to download from and the manifest's record block (or {})."""
    record = manifest.get("record")
    record = record if isinstance(record, dict) else {}
    if url is None:
        url = record.get("url")
        if not url:
            raise SystemExit(f"the {chapter.upper()} data archive is not published yet "
                             f"({manifest.get('record', 'no record named')}); give its "
                             "record URL, https://zenodo.org/records/<id>")
    return record_id(url), record


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("record_url", nargs="?", default=None,
                    help="Zenodo record URL, https://zenodo.org/records/<id> (default: "
                         "the record the chapter's manifest names)")
    ap.add_argument("--dest", type=Path, default=ROOT / "data/archive",
                    help="download folder (default: data/archive)")
    ap.add_argument("--chapter", choices=sorted(MANIFESTS), default="strata",
                    help="whose data archive: strata (default) or census")
    ap.add_argument("--manifest", type=Path, default=None,
                    help="JSON file mapping each archive file name to its SHA-256 (or to its "
                         "size and SHA-256) (default: the --chapter manifest)")
    ap.add_argument("--replace", action="store_true",
                    help="replace a present file whose checksum differs from the manifest")
    ap.add_argument("--extract", action="store_true", help="unpack downloaded archives")
    ap.add_argument("--verify-only", action="store_true",
                    help="only check the unpacked members in --dest against the manifest")
    ap.add_argument("--include", action="append", default=[], metavar="NAME",
                    help="also download this optional file of the manifest (repeatable)")
    ap.add_argument("--all", action="store_true",
                    help="also download every optional file of the manifest")
    args = ap.parse_args(argv)
    if args.manifest is None:
        args.manifest = MANIFESTS[args.chapter]

    manifest = json.loads(args.manifest.read_text())
    if args.verify_only:
        return verify_members(manifest, args.dest)
    listed = manifest.get("files", {})
    if not listed:
        raise SystemExit(f"{args.manifest} lists no files yet (the archive is not published); "
                         "nothing can be verified, so nothing is downloaded")
    optional = manifest.get("optional_files", {})
    unknown = sorted(set(args.include) - set(optional))
    if unknown:
        raise SystemExit(f"--include {', '.join(unknown)}: not an optional file of {args.manifest.name} "
                         f"(optional: {', '.join(sorted(optional)) or 'none'})")
    expected = {name: entry for name, entry in listed.items()
                if name not in optional or args.all or name in args.include}
    for name in sorted(set(listed) - set(expected)):
        print(f"{name}: optional ({optional[name]}); not downloaded "
              f"(--include {name} or --all downloads it)")
    args.dest.mkdir(parents=True, exist_ok=True)
    local = {name: args.dest / name for name in expected}
    if all(has_digest(path, expected[name]) for name, path in local.items()):
        print(f"all {len(local)} files present with the right checksum; Zenodo not contacted")
        if args.extract:
            for name, path in sorted(local.items()):
                if name.endswith((".zip", ".tar.gz", ".tgz")):
                    safe_extract(path, args.dest)
                    print(f"{name}: unpacked")
        return verify_members(manifest, args.dest) if args.extract else 0
    rid, record = resolve_record(args.record_url, manifest, args.chapter)
    other = record.get("other_files", {})
    with open_url(f"https://zenodo.org/api/records/{rid}", f"record {rid}") as response:
        names = record_files(json.load(response))
    for name in names:
        if name not in listed and name not in other:
            raise SystemExit(f"{name}: not listed in {args.manifest.name}; refused")
    lacking = sorted(set(expected) - set(names))
    if lacking:
        raise SystemExit(f"record {rid} lacks {', '.join(lacking)}; nothing is downloaded")
    for name in sorted(set(names) & set(other)):
        print(f"{name}: not a data file; not downloaded")
    for name in sorted((set(names) & set(listed)) - set(expected)):
        print(f"{name}: optional; not downloaded")
    for name in sorted(expected):
        target = args.dest / name
        if target.exists():
            if has_digest(target, expected[name]):
                print(f"{name}: present, checksum ok")
                if args.extract:
                    safe_extract(target, args.dest)
                continue
            if not args.replace:
                raise SystemExit(f"{name}: present with a different checksum; "
                                 "rerun with --replace to download it again")
        url = file_url(rid, record, name)
        partial = target.with_name(target.name + ".part")
        with open_url(url, name) as response, partial.open("wb") as out:
            shutil.copyfileobj(response, out)
        if not has_digest(partial, expected[name]):
            partial.unlink()
            raise SystemExit(f"{name}: checksum differs from {args.manifest.name}; removed")
        partial.replace(target)
        print(f"{name}: downloaded, checksum ok")
        if args.extract:
            safe_extract(target, args.dest)
    return verify_members(manifest, args.dest) if args.extract else 0


def verify_members(manifest: dict, dest: Path) -> int:
    """Check every member the manifest lists that is present under ``dest``."""
    bad, present, missing = [], 0, []
    for member in manifest.get("members", []):
        path = dest / member["path"]
        if not path.is_file():
            missing.append(member["path"])
            continue
        present += 1
        if path.stat().st_size != member["bytes"] or sha256(path) != member["sha256"]:
            bad.append(member["path"])
    print(f"members: {present} of {len(manifest.get('members', []))} present, "
          f"{len(missing)} missing, {len(bad)} differ from the manifest")
    for path in bad[:20]:
        print(f"  differs: {path}")
    for path in missing[:20]:
        print(f"  missing: {path}")
    return 1 if bad or missing else 0


if __name__ == "__main__":
    sys.exit(main())
