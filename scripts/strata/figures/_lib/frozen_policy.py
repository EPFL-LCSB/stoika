"""Check a frozen cohort policy against the SHA-256 that a measurement record pins.

A frozen policy is accepted when

(a) its SHA-256 equals the recorded pin (the original file), or
(b) it is a redaction of the pinned file: a JSON policy whose ``redaction`` block
    names the pin as ``original_sha256`` and whose ``design_sha256`` recomputes
    from the file itself.

A redaction keeps every design field of the original and drops only the
inventory entries (the file lists in ``INVENTORY_FIELDS``) that name files
outside the distribution. ``design_sha256`` is the SHA-256 of the canonical
JSON serialisation (sorted keys, no whitespace) of the policy without its
inventory fields and without the ``redaction`` block, so it is the same for the
original and for its redaction. A redaction sits at the path the records name,
or next to it as ``<stem>.redacted<suffix>``.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

#: Fields that list files with their digests; a redaction may drop entries from
#: them. Every other field is part of the design.
INVENTORY_FIELDS = ("script_sha256", "source_files", "production_changes_since_screen",
                    "historical_production_changes", "historical_packaging_changes")
REDACTED = ".redacted"
_REPORTED: set[str] = set()


def file_sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def design_sha256(policy: dict) -> str:
    """SHA-256 of the design: the policy without inventory fields and redaction block."""
    design = {k: v for k, v in policy.items() if k not in INVENTORY_FIELDS and k != "redaction"}
    text = json.dumps(design, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def stand_in(path: Path) -> Path:
    """Where the redaction of the policy at ``path`` is shipped."""
    path = Path(path)
    return path.with_name(path.stem + REDACTED + path.suffix)


def redaction_matches(path: Path, pinned: str) -> bool:
    """True when the file at ``path`` is a verified redaction of the pinned policy."""
    try:
        policy = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    block = policy.get("redaction") if isinstance(policy, dict) else None
    if not isinstance(block, dict):
        return False
    return (block.get("original_sha256") == pinned
            and block.get("design_sha256") == design_sha256(policy))


def verified_file(path: Path, pinned: str) -> Path | None:
    """The file that stands for the pinned policy at ``path``, or None.

    ``path`` itself when its SHA-256 is ``pinned``; otherwise ``path`` or its
    stand-in when it is a verified redaction (one line is printed per file).
    """
    path = Path(path)
    if not pinned:
        return None
    if path.is_file() and file_sha256(path) == pinned:
        return path
    for candidate in ((path, stand_in(path)) if path.suffix == ".json" else ()):
        if candidate.is_file() and redaction_matches(candidate, pinned):
            key = str(candidate)
            if key not in _REPORTED:
                _REPORTED.add(key)
                print(f"redacted policy verified: {candidate.name} stands for the recorded "
                      f"policy sha256={pinned} (design digest recomputed)", flush=True)
            return candidate
    return None


def verified_sha256(path: Path, pinned: str) -> str:
    """``pinned`` when the policy at ``path`` verifies; otherwise the file's own
    SHA-256 (``"missing"`` when there is no file), so a comparison with the pin fails."""
    if verified_file(path, pinned) is not None:
        return pinned
    path = Path(path)
    return file_sha256(path) if path.is_file() else "missing"
