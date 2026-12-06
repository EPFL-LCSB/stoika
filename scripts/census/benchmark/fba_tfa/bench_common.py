"""Paths, JSON I/O and append-only ledgers shared by the FBA/TFA benchmark modules.

Every module of the benchmark imports this first. It puts three folders on
``sys.path``: this folder (the benchmark modules), ``scripts/census`` (the
CENSUS machinery that is reused) and ``scripts/census/fba_tfa_benchmark``
(the preparation-stage independent validator). The exact solvers z3 4.15.8
and cvc5 1.4.1 are found as for every CENSUS script
(``scripts/census/census_toolchain.py``, ``docs/census/TOOLCHAIN.md``):
``$CENSUS_EXACT_DEPS``, else ``$CENSUS_TOOLCHAIN/exact-deps``, else
``~/.local/share/census-toolchain/exact-deps``.
"""
from __future__ import annotations

from contextlib import contextmanager
import gzip
import hashlib
import json
import os
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
CENSUS = REPO / "scripts" / "census"
PREP = CENSUS / "fba_tfa_benchmark"
# the rule of scripts/census/census_toolchain.py, restated so that sys.path keeps its order
EXACT_DEPS = Path(os.environ.get("CENSUS_EXACT_DEPS") or Path(
    os.environ.get("CENSUS_TOOLCHAIN") or "~/.local/share/census-toolchain") / "exact-deps").expanduser()
EXPERIMENT = REPO / "results" / "census" / "fba_tfa_benchmark"
FROZEN = REPO / "results" / "census" / "validation_campaign" / "frozen"
PROOF_TOOLS_SOURCE = REPO / "results" / "census" / "soundness_followup" / "C_brave_vs_expansion" / "proof_tools"
WORKER = CENSUS / "census_validation_worker.py"
EXPERIMENT_TAG = "fba_tfa_benchmark_20261126"

for _p in (str(EXACT_DEPS), str(PREP), str(CENSUS), str(HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def sha256_file(path) -> str:
    return sha256_bytes(Path(path).read_bytes())


def load(path):
    path = Path(path)
    if path.name.endswith(".gz"):
        with gzip.open(path, "rt") as stream:
            return json.load(stream)
    return json.loads(path.read_text())


def save(path, value, *, indent=1):
    """Atomic write; gzip with mtime 0 when the name ends in .gz."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(value, indent=indent, sort_keys=True, default=str) + "\n").encode()
    temp = path.with_name(path.name + ".tmp")
    if path.name.endswith(".gz"):
        with temp.open("wb") as stream, gzip.GzipFile(filename="", fileobj=stream, mode="wb", mtime=0) as gz:
            gz.write(raw)
    else:
        temp.write_bytes(raw)
    temp.replace(path)


def append_jsonl(path, record: dict) -> None:
    """Append one line and fsync it, so a killed process leaves complete lines."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    line = json.dumps(record, sort_keys=True, default=str) + "\n"
    with path.open("a") as stream:
        stream.write(line)
        stream.flush()
        os.fsync(stream.fileno())


def read_jsonl(path) -> list[dict]:
    path = Path(path)
    if not path.exists():
        return []
    out = []
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        try:
            out.append(json.loads(line))
        except json.JSONDecodeError:
            # A process killed mid-write may leave a truncated last line; it is reported, not parsed.
            out.append({"event": "truncated_line", "raw_prefix": line[:200]})
    return out


def utc() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


class _Record:
    def __init__(self):
        self.fields: dict = {}

    def done(self, **fields):
        self.fields.update(fields)


class CallLedger:
    """Append-only per-run call ledger.

    It implements the ``ledger.call(stage=, kind=, detail=)`` context manager
    that ``census_rational_smt.check_proof`` expects, so the archived proof
    checker is reused unchanged while every call lands in this run's ledger.
    """

    def __init__(self, path):
        self.path = Path(path)
        self.n_calls = 0

    def append(self, record: dict) -> None:
        append_jsonl(self.path, {"utc": utc(), **record})

    @contextmanager
    def call(self, *, stage, kind, detail=None):
        self.n_calls += 1
        number = self.n_calls
        record = _Record()
        t0 = time.perf_counter()
        self.append({"event": "call_start", "call": number, "stage": stage, "kind": kind, "detail": detail})
        try:
            yield record
        finally:
            self.append({"event": "call_end", "call": number, "stage": stage, "kind": kind,
                         "wall_sec": time.perf_counter() - t0, **record.fields})


def support_id(members) -> str:
    """Canonical, order-free identity of one counted support (CENSUS convention)."""
    from census_family_enumerator import support_id as _sid
    return _sid(frozenset(members))
