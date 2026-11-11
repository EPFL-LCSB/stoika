"""A frozen cohort policy is accepted as pinned, or as a verified redaction of the pinned file."""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

import pytest

_PATH = Path(__file__).resolve().parents[3] / "scripts/strata/figures/_lib/frozen_policy.py"
_spec = importlib.util.spec_from_file_location("frozen_policy_under_test", _PATH)
FP = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(FP)

POLICY = {
    "campaign": "example",
    "models": [{"model_id": "m1"}, {"model_id": "m2"}],
    "comparison_absolute_tolerance": 1e-06,
    "selection_path": "configs/example/selection.json",
    "script_sha256": {"scripts/kept.py": "a" * 64, "src/private/module.py": "b" * 64},
    "source_files": [{"path": "data/kept.json", "sha256": "c" * 64},
                     {"path": "data/private.json", "sha256": "d" * 64}],
}


def _write(path: Path, policy: dict) -> str:
    data = (json.dumps(policy, indent=1, sort_keys=True) + "\n").encode("utf-8")
    path.write_bytes(data)
    return hashlib.sha256(data).hexdigest()


def _redact(policy: dict, original_sha256: str) -> dict:
    red = json.loads(json.dumps(policy))
    red["script_sha256"].pop("src/private/module.py")
    red["source_files"] = [i for i in red["source_files"] if i["path"] != "data/private.json"]
    red["redaction"] = {"original_sha256": original_sha256,
                        "design_sha256": FP.design_sha256(policy),
                        "removed_entries": 2, "rule": "test"}
    return red


@pytest.fixture
def frozen(tmp_path):
    path = tmp_path / "pilot_policy.json"
    return path, _write(path, POLICY)


def test_pinned_original_is_accepted(frozen):
    path, pin = frozen
    assert FP.verified_file(path, pin) == path
    assert FP.verified_sha256(path, pin) == pin


def test_redaction_is_accepted_at_the_stand_in_and_in_place(tmp_path, frozen, capsys):
    path, pin = frozen
    red = _redact(POLICY, pin)
    assert FP.design_sha256(red) == FP.design_sha256(POLICY)
    stand_in = FP.stand_in(path)
    assert stand_in.name == "pilot_policy.redacted.json"
    _write(stand_in, red)
    path.unlink()
    assert FP.verified_file(path, pin) == stand_in
    assert FP.verified_sha256(path, pin) == pin
    assert "redacted policy verified" in capsys.readouterr().out
    in_place = tmp_path / "other" / "pilot_policy.json"
    in_place.parent.mkdir()
    _write(in_place, red)
    assert FP.verified_sha256(in_place, pin) == pin


def test_regenerated_file_at_the_path_does_not_hide_the_stand_in(frozen):
    path, pin = frozen
    _write(FP.stand_in(path), _redact(POLICY, pin))
    _write(path, dict(POLICY, campaign="regenerated"))
    assert FP.verified_file(path, pin) == FP.stand_in(path)


def test_tampered_design_field_is_rejected(frozen):
    path, pin = frozen
    red = _redact(POLICY, pin)
    red["comparison_absolute_tolerance"] = 1e-03
    _write(FP.stand_in(path), red)
    path.unlink()
    assert FP.verified_file(path, pin) is None
    assert FP.verified_sha256(path, pin) != pin


def test_wrong_original_sha256_is_rejected(frozen):
    path, pin = frozen
    _write(FP.stand_in(path), _redact(POLICY, "0" * 64))
    path.unlink()
    assert FP.verified_file(path, pin) is None
    assert FP.verified_sha256(path, pin) == "missing"


def test_missing_pin_is_rejected(frozen):
    path, _ = frozen
    _write(FP.stand_in(path), _redact(POLICY, None))
    assert FP.verified_file(path, None) is None
