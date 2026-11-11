"""
Render timing-only C3 panels from completed descriptive evidence.

Validate all 48 saved timing rows and summary ranges, then write a reviewed
adaptation. Native solvers, matrices, frozen analyzers and memory metrics are
not used. The original scientific figures remain intact.
"""

from __future__ import annotations

from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
from typing import Any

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

HERE = Path(__file__).resolve()
SOURCE = ROOT / "results/strata/cohort/scaling/screen"
OUTPUT = ROOT / "figures/strata/cohort/scaling/screen/reviewed"
COHORTS = {"baseline25": 25, "full100": 100}
BLOCKS = {0, 1, 2}
ARMS = {
    ("cobra", "reconstruct"),
    ("cobra", "cache"),
    ("cobra", "union"),
    ("strata", "reconstruct"),
    ("strata", "cache"),
    ("strata", "union"),
    ("native", "artifact_members"),
    ("native", "artifact_union"),
}
TIMING_FIELDS = (
    "total_seconds",
    "first_use_derived_seconds",
    "resident_later_two_conditions_seconds",
    "artifact_preparation_seconds",
)
FIRST_USE = "first_use_derived_seconds"
RESIDENT = "resident_later_two_conditions_seconds"
TIMING_ALLOWANCE = 1e-10
COLORS = {"cobra": "#81919e", "strata": "#277e8e", "native": "#716494"}


def relative(path: Path) -> str:
    return recorded_name(str(path.relative_to(ROOT)))


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition: bool, message: str) -> None:  # noqa: FBT001
    if not condition:
        raise ValueError(message)


def close(left: float, right: float, message: str) -> None:
    require(math.isfinite(left) and math.isfinite(right), message)
    require(abs(left - right) <= TIMING_ALLOWANCE, message)


def describe(values: list[float]) -> dict[str, Any]:
    return {
        "median": statistics.median(values),
        "min": min(values),
        "max": max(values),
        "n": len(values),
    }


def load_evidence() -> tuple[dict[str, Any], list[Path]]:
    inputs = [
        SOURCE / name for name in ("summary.json", "parity.json", "trial_metrics.csv")
    ]
    summary, parity = [json.loads(path.read_text()) for path in inputs[:2]]
    require(summary["campaign"] == "cohort_scaling_v2", "Unexpected campaign")
    require(summary["phase"] == parity["phase"] == "screen", "Unexpected phase")
    require(summary["parity"] == parity, "Summary/parity records differ")
    require(
        parity["state"] == "passed" and not parity["errors"], "C3 parity did not pass"
    )
    expected = {(c, *arm, b) for c in COHORTS for arm in ARMS for b in BLOCKS}
    require(parity["trials"] == len(expected), "C3 must have 48 qualified trials")
    require(set(summary["cohorts"]) == set(COHORTS), "C3 cohort set differs")
    with inputs[2].open(newline="") as stream:
        raw_rows = list(csv.DictReader(stream))
    require(len(raw_rows) == len(expected), "C3 timing CSV is incomplete")
    rows = []
    for row in raw_rows:
        record = {key: row[key] for key in ("cohort", "framework", "strategy")}
        record["block"] = int(row["block"])
        for key in TIMING_FIELDS:
            value = float(row[key])
            require(math.isfinite(value) and value >= 0, f"Invalid timing field: {key}")
            record[key] = value
        close(
            record[FIRST_USE],
            record["total_seconds"] + record["artifact_preparation_seconds"],
            "Native preparation plus reload does not match the saved first-use sum",
        )
        rows.append(record)
    observed = {(r["cohort"], r["framework"], r["strategy"], r["block"]) for r in rows}
    require(observed == expected, "C3 timing CSV has missing/duplicate arm/block rows")
    grouped: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        grouped[row["cohort"], row["framework"], row["strategy"]].append(row)
    displayed: dict[str, Any] = {}
    for cohort, count in COHORTS.items():
        saved = summary["cohorts"][cohort]
        gate = parity["cohort_gates"][cohort]
        require(saved["parity"] == gate, f"{cohort} parity differs")
        require(
            gate["state"] == "passed" and not gate["errors"], f"{cohort} did not pass"
        )
        require(gate["models"] == count, f"{cohort} model count differs")
        require(
            gate["conditions"] == len(BLOCKS), f"{cohort} must have three conditions"
        )
        require(
            gate["trials"] == len(ARMS) * len(BLOCKS), f"{cohort} trial count differs"
        )
        arms = {(a["framework"], a["strategy"]): a for a in saved["arm_summaries"]}
        require(set(arms) == ARMS, f"{cohort} summary arm set differs")
        timing_arms = []
        for framework, strategy in sorted(ARMS):
            values = sorted(
                grouped[cohort, framework, strategy], key=lambda row: row["block"]
            )
            require(
                {row["block"] for row in values} == BLOCKS, "Incomplete timing blocks"
            )
            metrics = {}
            for metric in TIMING_FIELDS:
                calculated = describe([row[metric] for row in values])
                frozen = arms[framework, strategy]["metrics"][metric]
                require(frozen["n"] == len(BLOCKS), "Timing summary n differs")
                for field in ("median", "min", "max"):
                    close(
                        calculated[field],
                        frozen[field],
                        f"{cohort}/{framework}/{strategy}/{metric}/{field} mismatch",
                    )
                metrics[metric] = calculated
            timing_arms.append(
                {"framework": framework, "strategy": strategy, "metrics": metrics}
            )
        selected = {}
        for boundary in (FIRST_USE, RESIDENT):
            selected[boundary] = [
                min(
                    [arm for arm in timing_arms if arm["framework"] == framework],
                    key=lambda arm, metric=boundary: (
                        arm["metrics"][metric]["median"],
                        arm["strategy"],
                    ),
                )
                for framework in ("cobra", "strata", "native")
            ]
        require(
            [(arm["framework"], arm["strategy"]) for arm in selected[FIRST_USE]]
            == [
                ("cobra", "union"),
                ("strata", "cache"),
                ("native", "artifact_members"),
            ],
            "First-use selected routes differ from the completed C3 findings",
        )
        require(
            [(arm["framework"], arm["strategy"]) for arm in selected[RESIDENT]]
            == [
                ("cobra", "cache"),
                ("strata", "cache"),
                ("native", "artifact_members"),
            ],
            "Resident selected routes differ from the completed C3 findings",
        )
        displayed[cohort] = {
            "model_count": count,
            "all_timing_arms": timing_arms,
            "selected": selected,
        }
    return {
        "trials": len(rows),
        "technical_blocks": len(BLOCKS),
        "selection_rule": "Lowest median within each framework and timing boundary",
        "cohorts": displayed,
        "scope": (
            "Three technical blocks on one host; cohort size/composition vary together"
        ),
    }, inputs


def render(data: dict[str, Any]) -> list[Path]:
    import matplotlib as mpl

    mpl.use("Agg")
    from matplotlib.lines import Line2D
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "svg.hashsalt": "strata_c3_timing_reviewed",
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.0))
    for column, saved in enumerate(data["cohorts"].values()):
        for row, metric in enumerate((FIRST_USE, RESIDENT)):
            axis = axes[row, column]
            selected = saved["selected"][metric]
            medians = [arm["metrics"][metric]["median"] for arm in selected]
            lower = [
                value - arm["metrics"][metric]["min"]
                for arm, value in zip(selected, medians, strict=True)
            ]
            upper = [
                arm["metrics"][metric]["max"] - value
                for arm, value in zip(selected, medians, strict=True)
            ]
            axis.bar(
                range(len(selected)),
                medians,
                color=[COLORS[arm["framework"]] for arm in selected],
                width=0.60,
                yerr=[lower, upper],
                capsize=5,
                error_kw={"linewidth": 1.2},
            )
            for position, (value, high) in enumerate(zip(medians, upper, strict=True)):
                axis.annotate(
                    f"{value:.3f}",
                    (position, value + high),
                    xytext=(0, 7),
                    textcoords="offset points",
                    ha="center",
                    fontsize=10,
                )
            labels = [
                f"COBRApy\n{'union' if metric == FIRST_USE else 'cache'}",
                "STRATA\ncache",
                "Native\nmembers",
            ]
            axis.set_xticks(range(len(selected)), labels)
            maximum = max(arm["metrics"][metric]["max"] for arm in selected)
            axis.set_ylim(0, maximum * 1.27)
            panel = "AB"[column] if row == 0 else "CD"[column]
            boundary = "first use" if row == 0 else "later two resident conditions"
            axis.set_title(
                f"{panel}  {saved['model_count']} models: {boundary}", pad=14
            )
            axis.set_ylabel("Seconds")
            if row == 0:
                native = selected[-1]["metrics"]["total_seconds"]
                axis.errorbar(
                    len(selected) - 1,
                    native["median"],
                    yerr=[
                        [native["median"] - native["min"]],
                        [native["max"] - native["median"]],
                    ],
                    fmt="o",
                    markersize=7,
                    markerfacecolor="white",
                    markeredgecolor="#263743",
                    color="#263743",
                    capsize=4,
                    linewidth=1.1,
                    zorder=5,
                )
                axis.annotate(
                    f"{native['median']:.3f}",
                    (len(selected) - 1, native["median"]),
                    xytext=(10, -2),
                    textcoords="offset points",
                    fontsize=9,
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.5},
                )
    fig.suptitle(
        "Cohort timing: construction advantage, similar resident execution",
        y=0.98,
        fontsize=14,
    )
    fig.text(
        0.5,
        0.925,
        "Selected fastest routes; medians and observed min-max "
        "across three technical blocks",
        ha="center",
        fontsize=10,
    )
    fig.legend(
        handles=[
            Line2D(
                [],
                [],
                linestyle="none",
                marker="o",
                markerfacecolor="white",
                markeredgecolor="#263743",
                markersize=7,
                label="Native prepared reload: artifact preparation excluded",
            )
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.10),
        frameon=False,
        fontsize=10,
    )
    fig.subplots_adjust(
        left=0.08, right=0.98, top=0.86, bottom=0.23, wspace=0.30, hspace=0.62
    )
    fig.text(
        0.5,
        0.025,
        "Native first use sums separate preparation and reload timers; "
        "it is not an enclosing wall timer.\n"
        "Legacy source capacities remain conditional. Two cohort sizes "
        "and compositions do not establish a scaling law.\n"
        "Observed technical ranges are not confidence intervals; "
        "all eight routes remain in the linked evidence table.",
        ha="center",
        va="bottom",
        fontsize=8.5,
    )
    OUTPUT.mkdir(parents=True, exist_ok=True)
    artifacts = []
    for extension in ("png", "pdf", "svg"):
        path = OUTPUT / f"timing.{extension}"
        kwargs: dict[str, Any] = {"dpi": 220, "bbox_inches": "tight", "pad_inches": 0.2}
        if extension == "pdf":
            kwargs["metadata"] = {"CreationDate": None, "ModDate": None}
        elif extension == "svg":
            kwargs["metadata"] = {"Date": None}
        fig.savefig(path, **kwargs)
        artifacts.append(path)
    plt.close(fig)
    return artifacts


def main() -> None:
    data, inputs = load_evidence()
    input_digests = {relative(path): digest(path) for path in inputs}
    renderer_digest = digest(HERE)
    original_directory = OUTPUT.parent
    originals = []
    originals.extend(path for path in original_directory.glob("*") if path.is_file())
    original_digests = {relative(path): digest(path) for path in originals}
    artifacts = render(data)
    caption = (
        "C3 reviewed timing-only figure. Panels A/B compare first use for "
        "25/100 original AGORA2 models; C/D compare the later two distinct "
        "conditions in a resident job. The plotted COBRApy, STRATA and native "
        "routes are selected by the registered lowest-median rule within each "
        "framework at each boundary. Bars are medians and whiskers observed "
        "min-max across three technical blocks, not confidence intervals. "
        "Native first use includes preparation plus fresh-job execution as "
        "a sum of separately measured paired timers. Hollow markers show "
        "native member execution with prepared artifacts; they exclude "
        "artifact preparation. Imports, frozen-source verification and "
        "final output writing are outside the fresh-job timer. "
        "All 48 trials passed the saved numerical-parity "
        "and independent flux-audit gates. "
        "Predictions remain conditional on source reconstruction capacities. "
        "Cohort size and composition vary together; two sizes "
        "do not establish an asymptotic scaling law. "
        "Only timing fields are used in this adaptation.\n\n"
        "[Full eight-route timing comparison]"
        "(../../../../../docs/strata/evidence/cohort_scaling_v2/SCREEN_REPORT.md). "
        "[All trial timings]"
        "(../../../../../results/strata/cohort/scaling/screen/trial_metrics.csv).\n"
    )
    caption_path = OUTPUT / "figure_caption.md"
    caption_path.write_text(caption)
    displayed_path = OUTPUT / "displayed_data.json"
    displayed_path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    artifacts.extend([caption_path, displayed_path])
    for path, expected in {**input_digests, **original_digests}.items():
        require(
            digest(ROOT / path) == expected,
            f"Input or preserved original changed: {path}",
        )
    require(digest(HERE) == renderer_digest, "Renderer changed during execution")
    manifest = {
        "state": "reviewed_timing_only_adaptation_completed",
        "renderer": relative(HERE),
        "renderer_sha256": renderer_digest,
        "input_sha256": input_digests,
        "preserved_original_sha256": original_digests,
        "trials": data["trials"],
        "technical_blocks": data["technical_blocks"],
        "solver_calls": 0,
        "native_matrix_reads": 0,
        "memory_metrics_used": False,
        "artifacts": {relative(path): digest(path) for path in artifacts},
    }
    path = OUTPUT / "manifest.json"
    path.write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
    print(  # noqa: T201
        json.dumps(
            {"reviewed_manifest": relative(path), "trials": data["trials"]}, indent=2
        )
    )


if __name__ == "__main__":
    main()
