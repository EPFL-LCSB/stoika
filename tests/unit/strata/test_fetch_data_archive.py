"""fetch_data_archive.py: missing members fail, present archives are unpacked."""
from __future__ import annotations

import hashlib
import importlib.util
import io
import json
import tarfile
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[3] / "scripts" / "strata" / "fetch_data_archive.py"


def _load():
    spec = importlib.util.spec_from_file_location("fetch_data_archive_under_test", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _archive(tmp_path: Path) -> tuple[Path, Path]:
    payload = b"record\n"
    tar_path = tmp_path / "dl" / "records.tar.gz"
    tar_path.parent.mkdir()
    with tarfile.open(tar_path, "w:gz") as tar:
        info = tarfile.TarInfo("results/x.json")
        info.size = len(payload)
        tar.addfile(info, io.BytesIO(payload))
    manifest = {"files": {"records.tar.gz": hashlib.sha256(tar_path.read_bytes()).hexdigest()},
                "members": [{"path": "results/x.json", "bytes": len(payload),
                             "sha256": hashlib.sha256(payload).hexdigest()}]}
    man_path = tmp_path / "manifest.json"
    man_path.write_text(json.dumps(manifest))
    return tar_path, man_path


def test_verify_only_fails_on_an_empty_folder(tmp_path):
    mod = _load()
    _, man = _archive(tmp_path)
    empty = tmp_path / "empty"
    empty.mkdir()
    assert mod.main(["https://zenodo.org/records/1", "--manifest", str(man),
                     "--dest", str(empty), "--verify-only"]) == 1


def test_extract_unpacks_archives_already_present_without_network(tmp_path, monkeypatch):
    mod = _load()
    tar_path, man = _archive(tmp_path)

    def no_network(*args, **kwargs):
        raise AssertionError("Zenodo must not be contacted when every file is present")

    monkeypatch.setattr(mod.urllib.request, "urlopen", no_network)
    dest = tar_path.parent
    assert mod.main(["https://zenodo.org/records/1", "--manifest", str(man),
                     "--dest", str(dest), "--extract"]) == 0
    assert (dest / "results/x.json").read_bytes() == b"record\n"
    assert mod.main(["https://zenodo.org/records/1", "--manifest", str(man),
                     "--dest", str(dest), "--verify-only"]) == 0


def _with_record(man: Path, rid: str = "7") -> None:
    manifest = json.loads(man.read_text())
    manifest["record"] = {"url": f"https://zenodo.org/records/{rid}",
                          "other_files": {"REPRODUCE.md": "", "SHA256SUMS": "",
                                          "stoika-v0.2.0-source.tar.gz": ""}}
    man.write_text(json.dumps(manifest))


def test_downloads_only_the_data_files_from_the_record_named_by_the_manifest(tmp_path, monkeypatch):
    mod = _load()
    tar_path, man = _archive(tmp_path)
    _with_record(man)
    payload = tar_path.read_bytes()
    listing = {"files": [{"key": k} for k in ("records.tar.gz", "REPRODUCE.md", "SHA256SUMS",
                                              "stoika-v0.2.0-source.tar.gz")]}
    asked = []

    def fake(url, timeout=None):
        asked.append(url)
        if url == "https://zenodo.org/api/records/7":
            return io.BytesIO(json.dumps(listing).encode())
        assert url == "https://zenodo.org/records/7/files/records.tar.gz?download=1", url
        return io.BytesIO(payload)

    monkeypatch.setattr(mod.urllib.request, "urlopen", fake)
    dest = tmp_path / "out"
    assert mod.main(["--manifest", str(man), "--dest", str(dest), "--extract"]) == 0
    assert (dest / "results/x.json").read_bytes() == b"record\n"
    assert len(asked) == 2 and not (dest / "REPRODUCE.md").exists()


def test_an_unpublished_record_is_refused_and_nothing_is_written(tmp_path, monkeypatch):
    mod = _load()
    _, man = _archive(tmp_path)
    _with_record(man)

    def not_public(url, timeout=None):
        raise mod.urllib.error.HTTPError(url, 404, "NOT FOUND", None, None)

    monkeypatch.setattr(mod.urllib.request, "urlopen", not_public)
    dest = tmp_path / "out"
    try:
        mod.main(["--manifest", str(man), "--dest", str(dest)])
    except SystemExit as exc:
        assert "not published yet" in str(exc)
    else:
        raise AssertionError("an unpublished record must stop the download")
    assert list(dest.iterdir()) == []


def test_a_file_the_manifest_does_not_know_is_refused(tmp_path, monkeypatch):
    mod = _load()
    _, man = _archive(tmp_path)
    _with_record(man)
    listing = {"files": [{"key": "records.tar.gz"}, {"key": "unexpected.bin"}]}
    monkeypatch.setattr(mod.urllib.request, "urlopen",
                        lambda url, timeout=None: io.BytesIO(json.dumps(listing).encode()))
    try:
        mod.main(["--manifest", str(man), "--dest", str(tmp_path / "out")])
    except SystemExit as exc:
        assert "unexpected.bin" in str(exc)
    else:
        raise AssertionError("an unknown file must be refused")


CENSUS_TITLE = ("CENSUS: Identifying reactions across alternative minimal and "
                "near-minimal metabolic networks (software and reproducibility materials)")
CENSUS_MANIFEST = SCRIPT.parents[2] / "scripts/census/data_archive_manifest.json"


def test_strata_and_census_name_their_own_records():
    root = SCRIPT.parents[2]
    strata = json.loads((root / "scripts/strata/data_archive_manifest.json").read_text())
    assert strata["record"]["doi"] == "10.5281/zenodo.24800068"
    assert strata["record"]["url"] == "https://zenodo.org/records/24800068"
    assert strata["record"]["release"] == "v0.2.0"
    assert strata["record"]["title"] == (
        "STRATA: explicit formulation and efficient solver model construction for "
        "genome-scale metabolic modelling (software and reproducibility materials)")
    assert len(strata["files"]) + len(strata["record"]["other_files"]) == 10
    census = json.loads(CENSUS_MANIFEST.read_text())
    record = census["record"]
    assert (record["id"], record["doi"], record["release"], record["title"]) == (
        "24893663", "10.5281/zenodo.24893663", "v0.3.0", CENSUS_TITLE)
    assert record["url"] == "https://zenodo.org/records/24893663"
    assert record["doi_url"] == "https://doi.org/10.5281/zenodo.24893663"
    assert record["file_url"] == "https://zenodo.org/records/24893663/files/{name}?download=1"
    assert sorted(record["other_files"]) == ["REPRODUCE.md", "SHA256SUMS",
                                             "stoika-v0.3.0-source.tar.gz"]
    # 12 data and support files plus the 3 other files: every file of the record
    assert len(census["files"]) == 12 and len(census["files"]) + len(record["other_files"]) == 15
    assert set(census["optional_files"]) == {"census_proof_artifacts.tar.gz"} <= set(census["files"])
    assert set(census["archive_files"]) | set(census["record_files"]) == set(census["files"])
    for name, entry in census["files"].items():
        described = census["archive_files"].get(name) or census["record_files"][name]
        assert entry["sha256"] == described["sha256"]
        assert entry["bytes"] == described.get("download_bytes", described.get("bytes"))
    text = CENSUS_MANIFEST.read_text()
    assert "uploads" not in text and "pending" not in json.dumps(record)  # private draft URL
    assert "24800068" not in json.dumps(record) and "24893663" not in json.dumps(strata["record"])


def _census_copy(tmp_path: Path) -> tuple[Path, dict[str, bytes]]:
    """The CENSUS manifest with its file digests replaced by those of small payloads."""
    manifest = json.loads(CENSUS_MANIFEST.read_text())
    payloads = {name: f"{name}\n".encode() for name in manifest["files"]}
    manifest["files"] = {name: {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}
                         for name, data in payloads.items()}
    manifest["members"] = []
    path = tmp_path / "census_manifest.json"
    path.write_text(json.dumps(manifest))
    return path, payloads


def test_census_downloads_from_its_record_and_the_proof_archive_only_on_request(
        tmp_path, monkeypatch):
    mod = _load()
    man, payloads = _census_copy(tmp_path)
    other = ("stoika-v0.3.0-source.tar.gz", "REPRODUCE.md", "SHA256SUMS")
    listing = {"files": [{"key": k} for k in (*payloads, *other)]}
    asked = []
    prefix = "https://zenodo.org/records/24893663/files/"

    def fake(url, timeout=None):
        asked.append(url)
        if url == "https://zenodo.org/api/records/24893663":
            return io.BytesIO(json.dumps(listing).encode())
        assert url.startswith(prefix) and url.endswith("?download=1"), url
        return io.BytesIO(payloads[url[len(prefix):-len("?download=1")]])

    monkeypatch.setattr(mod.urllib.request, "urlopen", fake)
    dest = tmp_path / "out"
    assert mod.main(["--chapter", "census", "--manifest", str(man), "--dest", str(dest)]) == 0
    proof = "census_proof_artifacts.tar.gz"
    assert sorted(p.name for p in dest.iterdir()) == sorted(set(payloads) - {proof})
    assert len(asked) == 12 and not any(proof in u for u in asked)
    asked.clear()
    assert mod.main(["--chapter", "census", "--manifest", str(man), "--dest", str(dest),
                     "--include", proof]) == 0
    assert asked == ["https://zenodo.org/api/records/24893663", prefix + proof + "?download=1"]
    assert (dest / proof).read_bytes() == payloads[proof]
    asked.clear()
    assert mod.main(["--chapter", "census", "--manifest", str(man), "--dest", str(dest),
                     "--all"]) == 0
    assert asked == []  # every file present with its checksum: Zenodo not contacted


def test_census_refuses_while_its_record_is_unpublished(tmp_path, monkeypatch):
    mod = _load()
    asked = []

    def not_public(url, timeout=None):
        asked.append(url)
        raise mod.urllib.error.HTTPError(url, 404, "NOT FOUND", None, None)

    monkeypatch.setattr(mod.urllib.request, "urlopen", not_public)
    dest = tmp_path / "out"
    try:
        mod.main(["--chapter", "census", "--dest", str(dest), "--extract"])
    except SystemExit as exc:
        assert "not published yet" in str(exc) and "24893663" in str(exc)
    else:
        raise AssertionError("an unpublished record must stop the download")
    assert asked == ["https://zenodo.org/api/records/24893663"]
    assert list(dest.iterdir()) == []


def test_optional_files_are_downloaded_only_when_asked(tmp_path, monkeypatch):
    mod = _load()
    tar_path, man = _archive(tmp_path)
    _with_record(man)
    manifest = json.loads(man.read_text())
    manifest["files"]["proofs.tar.gz"] = "0" * 64
    manifest["optional_files"] = {"proofs.tar.gz": "proof files"}
    man.write_text(json.dumps(manifest))
    payload = tar_path.read_bytes()
    listing = {"files": [{"key": k} for k in ("records.tar.gz", "proofs.tar.gz", "REPRODUCE.md")]}
    asked = []

    def fake(url, timeout=None):
        asked.append(url)
        if url == "https://zenodo.org/api/records/7":
            return io.BytesIO(json.dumps(listing).encode())
        assert url == "https://zenodo.org/records/7/files/records.tar.gz?download=1", url
        return io.BytesIO(payload)

    monkeypatch.setattr(mod.urllib.request, "urlopen", fake)
    dest = tmp_path / "out"
    assert mod.main(["--manifest", str(man), "--dest", str(dest), "--extract"]) == 0
    assert len(asked) == 2 and not (dest / "proofs.tar.gz").exists()
    try:
        mod.main(["--manifest", str(man), "--dest", str(dest), "--include", "other.tar.gz"])
    except SystemExit as exc:
        assert "not an optional file" in str(exc)
    else:
        raise AssertionError("an unknown --include name must be refused")
