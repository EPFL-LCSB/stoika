"""
Render a readable C4 main figure from completed, qualified summaries only.

No solver imports, native matrices, raw flux vectors or frozen producer edits.
Execution must wait until root confirms the completed offline parity gate.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
from typing import Any

import frozen_policy  # accepts the pinned policy or a verified redaction of it

ROOT = Path(__file__).resolve().parents[4]


def _recorded_names():
    """(folder here, folder as recorded) from recorded_paths.json, longest first."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), "recorded_paths.json")
    with open(spec, encoding="utf-8") as handle:
        prefixes = json.load(handle)["prefixes"]
    pairs = [(new.rstrip("/"), old.rstrip("/")) for old, new in prefixes.items()
             if old.startswith(("results/", "configs/", "data/"))]
    return sorted(pairs, key=lambda pair: -len(pair[0]))


_RECORDED_NAMES = _recorded_names()


def recorded_name(rel):
    """Name a path of this layout as the measurement records name it (the
    working layout they were measured in); other paths are returned unchanged."""
    for new, old in _RECORDED_NAMES:
        if rel == new or rel.startswith(new + "/"):
            return old + rel[len(new):]
    return rel

PRODUCER = Path(__file__).resolve()
SOURCE = ROOT / "results/strata/cohort/confirmation/confirm/analysis"
POLICY = ROOT / "configs/strata/cohort/confirmation/pilot_policy.json"
DESTINATION = ROOT / "figures/strata/cohort/confirmation/confirm/reviewed"
N_TRIALS = 20
N_BLOCKS = 5
N_MODELS = 100
N_CONDITIONS = 3
N_ARMS = 4
N_REQUESTED_CONDITIONS = 300
N_DISTINCT_CONDITIONS = 298
N_ANSWERS = 18000
AUDIT_ALLOWANCE = 1e-6
DECIMAL_LABEL_THRESHOLD = 100
ARMS = [
    ("strata", "cache"),
    ("cobra", "union"),
    ("cobra", "cache"),
    ("native", "artifact_members"),
]
COLORS = {
    ("strata", "cache"): "#267d87",
    ("cobra", "union"): "#bd7958",
    ("cobra", "cache"): "#d6a78d",
    ("native", "artifact_members"): "#79778c",
}
LABELS = {
    ("strata", "cache"): "STRATA cache",
    ("cobra", "union"): "COBRApy union",
    ("cobra", "cache"): "COBRApy cache",
    ("native", "artifact_members"): "Native members",
}
EXPECTED_COUNTS = {
    "accepted_optimal": 12340,
    "executed_solves": 12260,
    "reused_accepted_answers": 80,
    "unavailable": 5580,
    "not_run": 80,
}
PANELS = [
    {
        "letter": "A",
        "metric": "first_use_enclosing_seconds",
        "arms": ARMS,
        "title": "Application first use",
        "xlabel": "Seconds · contiguous first-use wall",
        "scope": (
            "Framework query-worker subprocess; native member preparation "
            "immediately followed by reload/query subprocess, one enclosing wall "
            "timer."
        ),
    },
    {
        "letter": "B",
        "metric": "resident_later_two_conditions_seconds",
        "arms": ARMS,
        "title": "Later resident conditions",
        "xlabel": "Seconds · two distinct conditions",
        "scope": (
            "Two subsequent condition passes on resident instances, including "
            "updates, solves, full retrieval and checks; not repeated identical "
            "queries."
        ),
    },
    {
        "letter": "C",
        "metric": "construction_or_reload_seconds",
        "arms": [("cobra", "cache"), ("strata", "cache"), ("cobra", "union")],
        "title": "Recorded construction phase",
        "xlabel": "Seconds · construction only",
        "scope": (
            "Framework construction component only. The two caches construct "
            "matched member problems; the union constructs one larger common "
            "problem. Common preparation, union-coordinate assembly and later "
            "solving are separate costs. No native reload is presented as "
            "construction."
        ),
    },
    {
        "letter": "D",
        "metric": "sequential_worker_process_peak_rss_mib",
        "arms": ARMS,
        "title": "Worker memory peaks",
        "xlabel": "MiB · worker VmHWM\nBefore final output writing",
        "scope": (
            "Framework query-worker VmHWM; native max(producer VmHWM, query- "
            "worker VmHWM). Includes imports/verification through cleanup, "
            "excludes later final serialization and coordinating-process memory; "
            "not total-system peak."
        ),
    },
]


def read(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text())


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rel(path: Path) -> str:
    return recorded_name(str(path.relative_to(ROOT)))


def require(value: bool, message: str) -> None:  # noqa: FBT001
    if not value:
        raise ValueError(message)


def near(left: float, right: float, message: str) -> None:
    require(math.isfinite(left) and math.isfinite(right), message + ": nonfinite")
    require(math.isclose(left, right, rel_tol=1e-12, abs_tol=1e-10), message)


def load_checked() -> dict[str, Any]:  # noqa: PLR0915
    """Gate the small descriptive artifacts; do not re-read biological models."""
    paths = {
        "summary": SOURCE / "summary.json",
        "metrics": SOURCE / "trial_metrics.csv",
        "parity": SOURCE / "parity.json",
        "manifest": SOURCE / "analysis_manifest.json",
        "policy": POLICY,
    }
    data = read(paths["summary"])
    parity = read(paths["parity"])
    manifest = read(paths["manifest"])
    policy_pin = manifest["inputs"].get(rel(POLICY))
    policy_file = frozen_policy.verified_file(POLICY, policy_pin)
    require(policy_file is not None, "Analyzed policy hash mismatch")
    policy = read(policy_file)
    require(
        manifest.get("solver_calls") == 0,
        "Expected completed offline analysis provenance",
    )
    for name in ("summary", "metrics", "parity"):
        require(
            manifest["outputs"].get(rel(paths[name])) == sha(paths[name]),
            "Analyzed artifact hash mismatch: " + name,
        )
    require(
        frozen_policy.verified_sha256(POLICY, policy_pin) == policy_pin,
        "Analyzed policy hash mismatch",
    )
    require(data["parity"] == parity, "Summary/parity mismatch")
    require(
        parity["state"] == "passed" and not parity["errors"],
        "Completed numerical qualification required",
    )
    require(
        parity["policy_sha256"] == data["policy_sha256"] == policy_pin,
        "Policy identity mismatch",
    )
    for key, expected in {
        "trials": 20,
        "models": 100,
        "conditions": 3,
        "outcome_groups": 900,
    }.items():
        require(parity[key] == expected, "Unexpected qualification population: " + key)
    require(data["phase"] == parity["phase"] == "confirm", "Not confirmation evidence")
    require(
        data["requested_member_conditions_per_trial"] == N_REQUESTED_CONDITIONS,
        "Unexpected requested conditions",
    )
    require(
        data["novel_member_conditions_per_trial"] == N_DISTINCT_CONDITIONS,
        "Unexpected distinct conditions",
    )
    require(
        len(policy["models"]) == N_MODELS and len(policy["conditions"]) == N_CONDITIONS,
        "Changed source population",
    )
    require(
        {(a["framework"], a["strategy"]) for a in policy["arms"]} == set(ARMS),
        "Changed registered arms",
    )
    require(
        len(policy["execution_blocks"]["confirm"]) == N_BLOCKS,
        "Five registered blocks required",
    )
    require(
        parity["maximum_objective_spread"]
        <= policy["comparison_absolute_tolerance"]
        == AUDIT_ALLOWANCE,
        "Scalar gate failed",
    )
    require(
        parity["maximum_independent_witness_violation"]
        <= policy["audit_absolute_tolerance"]
        == AUDIT_ALLOWANCE,
        "Witness gate failed",
    )
    for key, expected in EXPECTED_COUNTS.items():
        require(
            parity["counts"].get(key, 0) == expected,
            "Changed pinned outcome count: " + key,
        )
    require(
        sum(parity["counts"][k] for k in ("accepted_optimal", "unavailable", "not_run"))
        == N_ANSWERS,
        "Unexpected requested answer count",
    )
    for condition, positive in {
        "western_anoxic": 97,
        "high_fiber_anoxic": 97,
        "western_oxic": 99,
    }.items():
        phenotype = data["phenotypes"][condition]
        require(
            phenotype["positive_growth_models"] == positive
            and phenotype["nonpositive_growth_models"] == N_MODELS - positive
            and phenotype["unqualified_growth_models"] == 0,
            "Changed qualified phenotype counts: " + condition,
        )
    with paths["metrics"].open(newline="") as stream:
        trials = list(csv.DictReader(stream))
    grid = [(r["framework"], r["strategy"], int(r["block"])) for r in trials]
    expected_grid = {(f, s, b) for f, s in ARMS for b in range(N_BLOCKS)}
    require(
        len(grid) == N_TRIALS
        and len(set(grid)) == N_TRIALS
        and set(grid) == expected_grid,
        "Incomplete/duplicate metrics grid",
    )
    summaries = {
        (r["framework"], r["strategy"]): r["metrics"] for r in data["arm_summaries"]
    }
    require(
        len(data["arm_summaries"]) == N_ARMS and set(summaries) == set(ARMS),
        "Unexpected arm summaries",
    )
    # Recompute every available metric summary, not just plotted medians.
    checked_metrics = 0
    for arm, summary in summaries.items():
        selected = sorted(
            (r for r in trials if (r["framework"], r["strategy"]) == arm),
            key=lambda r: int(r["block"]),
        )
        for metric, values in summary.items():
            numbers = [float(r[metric]) for r in selected]
            require(
                len(numbers) == values["n"] == N_BLOCKS
                and all(math.isfinite(v) and v >= 0 for v in numbers),
                "Invalid metric " + metric,
            )
            for stat, expected in {
                "median": statistics.median(numbers),
                "min": min(numbers),
                "max": max(numbers),
            }.items():
                near(values[stat], expected, f"Summary mismatch: {arm}/{metric}/{stat}")
            checked_metrics += 1
        for r in selected:
            metric = {
                name: float(value)
                for name, value in r.items()
                if name not in {"framework", "strategy", "block"}
            }
            near(
                metric["first_use_derived_seconds"],
                metric["total_seconds"] + metric["artifact_preparation_seconds"],
                "Derived sum identity",
            )
            near(
                metric["sequential_worker_process_peak_rss_mib"],
                max(
                    metric["execution_local_worker_peak_rss_mib"],
                    metric["artifact_preparation_exec_local_peak_rss_mib"],
                ),
                "Sequential memory identity",
            )
            require(
                metric["first_use_enclosing_seconds"]
                >= metric["worker_subprocess_seconds"]
                + metric["artifact_preparation_subprocess_seconds"],
                "Contiguous timing enclosure",
            )
            require(
                metric["worker_subprocess_seconds"] >= metric["total_seconds"],
                "Worker timing enclosure",
            )
            if arm[0] != "native":
                require(
                    metric["artifact_preparation_seconds"]
                    == metric["artifact_preparation_exec_local_peak_rss_mib"]
                    == 0,
                    "Unexpected framework artifact cost",
                )
    panels = []
    for panel in PANELS:
        plotted = []
        for arm in panel["arms"]:
            values = summaries[arm][panel["metric"]]
            blocks = [
                float(r[panel["metric"]])
                for r in sorted(trials, key=lambda r: int(r["block"]))
                if (r["framework"], r["strategy"]) == arm
            ]
            plotted.append(
                {
                    "framework": arm[0],
                    "strategy": arm[1],
                    "label": LABELS[arm],
                    **values,
                    "values_by_block": blocks,
                }
            )
        panels.append(
            {k: v for k, v in panel.items() if k != "arms"} | {"values": plotted}
        )
    return {
        "campaign": "cohort_confirmation_v1",
        "state": "passed_completed_descriptive_input_checks",
        "panels": panels,
        "parity": parity,
        "checked_metric_summaries": checked_metrics,
        "requested_answers": 18000,
        "technical_blocks": 5,
        "source_boundaries": {
            k: data[k]
            for k in (
                "timing_boundary",
                "external_timing",
                "memory_primary",
                "memory_combination",
            )
        },
        "inputs": {rel(path): policy_pin if path == POLICY else sha(path)
                   for path in paths.values()},
    }


CAPTION = (
    "Independent 100-model confirmation with five paired technical blocks and "
    "four fixed strategies. All 20 trials pass the registered status/scalar and "
    "independently reconstructed full-flux checks. Bars show medians; whiskers "
    "show the observed minimum and maximum, not confidence intervals. A: "
    "contiguous application first-use wall, including process startup/imports, "
    "verification and final query output. The native bar encloses member-package "
    "preparation followed immediately by its fresh reload/query worker; it is "
    "measured, not a sum of separate timers. B: the later two distinct condition "
    "requests on resident instances, including updates, solves and full result "
    "checks. C: recorded executable-problem construction components. The two "
    "member caches construct matched member problems; the COBRApy union builds a "
    "different common problem. This phase excludes common input/condition "
    "preparation, union-coordinate assembly and numerical solving; it is not the "
    "complete job cost. D: execution-local /proc VmHWM through cleanup before "
    "final result serialization. For native artifacts the bar is max(producer, "
    "query worker); coordinating-process memory and later final serialization are "
    "excluded. It is not total-system peak. Common native artifacts are available "
    "to either framework. Individual model capacities remain conditional on the "
    "declared source auxiliary allowances. All strategies, internal-job and "
    "artifact-ready reload boundaries, and paired derived preparation-plus-job "
    "sums remain in the detailed report; none is substituted for the measured "
    "contiguous interval. No new solves, biological validation, significance "
    "claim or scaling-law inference is made by this rendering.\n"
)


def render(data: dict[str, Any]) -> None:
    import matplotlib as mpl

    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    import numpy as np

    DESTINATION.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 12,
            "axes.titlesize": 13,
            "axes.labelsize": 11.5,
            "xtick.labelsize": 11,
            "ytick.labelsize": 11.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "svg.hashsalt": "strata-c4-reviewed-v1",
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(9, 8.3), layout="constrained")
    fig.set_constrained_layout_pads(w_pad=0.10, h_pad=0.12, wspace=0.14, hspace=0.12)
    for ax, panel in zip(axes.flat, data["panels"], strict=False):
        rows = panel["values"]
        medians = [r["median"] for r in rows]
        errors = np.asarray(
            [
                [r["median"] - r["min"] for r in rows],
                [r["max"] - r["median"] for r in rows],
            ]
        )
        labels = [r["label"] for r in rows]
        if panel["letter"] == "A":
            labels = [
                "Native members\nprepare + reload" if x == "Native members" else x
                for x in labels
            ]
        if panel["letter"] == "D":
            labels = [
                "Native members\nmax(prep, query)" if x == "Native members" else x
                for x in labels
            ]
        colors = [COLORS[(r["framework"], r["strategy"])] for r in rows]
        ax.barh(
            range(len(rows)),
            medians,
            height=0.57,
            color=colors,
            xerr=errors,
            error_kw={"elinewidth": 1.2, "capsize": 3, "capthick": 1.2},
            zorder=3,
        )
        ax.set_yticks(range(len(rows)), labels)
        ax.invert_yaxis()
        ax.set_title(panel["letter"] + "  " + panel["title"], loc="left", pad=14)
        ax.set_xlabel(panel["xlabel"], labelpad=10)
        largest = max(r["max"] for r in rows)
        ax.set_xlim(0, largest * 1.25 if largest else 1)
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.grid(axis="x", color="#e7e9ea", linewidth=0.6, zorder=0)
        ax.tick_params(axis="y", length=0, pad=7)
        for i, row in enumerate(rows):
            value = (
                f"{row['median']:.1f}"
                if row["median"] < DECIMAL_LABEL_THRESHOLD
                else f"{row['median']:,.0f}"
            )
            ax.text(row["max"] + largest * 0.025, i, value, va="center", fontsize=11.5)
    fig.suptitle(
        "100 microbial models · three declared conditions\n"
        "Five paired technical blocks · medians and observed ranges",
        fontsize=14,
    )
    outputs = []
    for extension in ("png", "pdf", "svg"):
        path = DESTINATION / ("confirmation_main." + extension)
        kwargs = (
            {"dpi": 200}
            if extension == "png"
            else {"metadata": {"CreationDate": None, "ModDate": None}}
            if extension == "pdf"
            else {"metadata": {"Date": None}}
        )
        fig.savefig(path, **kwargs)
        outputs.append(path)
    plt.close(fig)
    displayed = DESTINATION / "displayed_data.json"
    displayed.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    outputs.append(displayed)
    caption = DESTINATION / "figure_caption.md"
    caption.write_text(CAPTION)
    outputs.append(caption)
    manifest = {
        "campaign": data["campaign"],
        "producer": rel(PRODUCER),
        "producer_sha256": sha(PRODUCER),
        "inputs": data["inputs"],
        "outputs": {rel(path): sha(path) for path in outputs},
        "native_models_created": 0,
        "solver_calls": 0,
        "raw_flux_vectors_read": 0,
        "source_artwork_modified": False,
        "qualification": data["state"],
        "checked_metric_summaries": data["checked_metric_summaries"],
        "plotted_cells": sum(len(p["values"]) for p in data["panels"]),
    }
    (DESTINATION / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    print(  # noqa: T201 - concise command-line completion report
        json.dumps(
            {
                "state": manifest["qualification"],
                "outputs": [rel(p) for p in outputs],
                "plotted_cells": manifest["plotted_cells"],
                "solver_calls": 0,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    render(load_checked())
