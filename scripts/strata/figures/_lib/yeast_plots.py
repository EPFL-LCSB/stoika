"""
Adapt completed Y5/Y6 figures without solving or reprocessing native matrices.

Read the saved descriptive summaries and tables, require their consistency, and
write new artwork only in each campaign's ``reviewed`` figure directory. Frozen
analyzers and their original artwork are not imported or modified.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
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

RENDERER = Path(__file__).resolve()
OLD_COLOR = "#81919e"
NEW_COLOR = "#277e8e"
FLOOR_COLOR = "#c36543"
NATIVE_OPTIMAL = 2
Y5_COVERED = 3182
Y5_CHANGED = 1226
Y5_STAGES = 4
Y5_ARMS = ["old_sign", "corrected_sign"]
Y6_SOURCE = 3171
Y6_RETAINED = 1879
Y6_EXCLUDED = 1292
Y6_COMPARISONS = 4
TARGETS = [
    ("r_1129", "CoA transport"),
    ("r_3654", "Phosphoinositide transport"),
    ("r_1758", "Ergosterol transport"),
    ("r_2054", "Epoxysqualene transport"),
    ("r_2508", "PC methylation"),
    ("r_2510", "PC methylation"),
]


def read_json(path: Path) -> Any:
    return json.loads(path.read_text())


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def relative(path: Path) -> str:
    return recorded_name(str(path.relative_to(ROOT)))


def require(condition: bool, message: str) -> None:  # noqa: FBT001
    if not condition:
        raise ValueError(message)


def boolean(value: str) -> bool:
    require(value in {"True", "False"}, f"Unexpected CSV Boolean: {value!r}")
    return value == "True"


def close(left: float, right: float, message: str, allowance: float = 1e-12) -> None:
    require(math.isfinite(left) and math.isfinite(right), message + ": nonfinite")
    require(abs(left - right) <= allowance, message)


def load_y5() -> dict[str, Any]:
    result = ROOT / "results/strata/yeast/pka_replay"
    inputs = [
        result / "analysis/summary.json",
        result / "analysis/causal_table.csv",
        result / "preflight/reaction_deltas.csv",
        ROOT / "configs/strata/yeast/pka_replay/protocol.json",
    ]
    summary = read_json(inputs[0])
    causal = read_csv(inputs[1])
    reactions = read_csv(inputs[2])
    policy = read_json(inputs[3])
    require(
        summary["state"] == "completed_independent_saved_primal_audit",
        "Y5 saved-primal qualification is incomplete",
    )
    require(
        summary["completed_numerical_stages"] == Y5_STAGES, "Unexpected Y5 stage count"
    )
    require(policy["arms"] == Y5_ARMS, "Unexpected Y5 arms")
    require(len(causal) == len(Y5_ARMS), "Y5 causal table must contain two arms")
    require(
        len(reactions) == Y5_COVERED, "Y5 reaction table must contain all 3182 means"
    )
    require(
        len({row["reaction_id"] for row in reactions}) == Y5_COVERED,
        "Duplicate Y5 reaction",
    )
    deltas = [float(row["mean_delta_kj"]) for row in reactions]
    require(all(math.isfinite(value) for value in deltas), "Nonfinite Y5 mean delta")
    threshold = float(policy["mean_replay_allowance_kj"])
    changed = [value for value in deltas if abs(value) > threshold]
    require(
        len(changed)
        == summary["preflight"]["changed_reaction_means_above_allowance"]
        == Y5_CHANGED,
        "Y5 changed-mean count differs from the completed summary",
    )
    require(summary["preflight"]["Gibbs_rows"] == Y5_COVERED, "Unexpected Y5 coverage")
    close(
        max(abs(value) for value in deltas),
        float(summary["preflight"]["maximum_absolute_reaction_shift_kj"]),
        "Y5 maximum mean shift differs from the completed summary",
    )
    by_reaction = {row["reaction_id"]: float(row["mean_delta_kj"]) for row in reactions}
    for reaction in policy["unchanged_methylations"]:
        require(
            by_reaction[reaction] == 0.0, f"Y5 negative control changed: {reaction}"
        )
    by_arm = {row["arm"]: row for row in causal}
    require(set(by_arm) == set(policy["arms"]), "Y5 causal table has unexpected arms")
    for arm in policy["arms"]:
        row, saved = by_arm[arm], summary["arms"][arm]
        require(
            int(row["primary_native_status"]) == NATIVE_OPTIMAL,
            f"Y5 {arm} is not native optimal",
        )
        require(
            saved["primary_outcome"] == "qualified_at_declared_tolerances",
            f"Y5 {arm} primary is not qualified",
        )
        close(
            float(row["primary_biomass"]),
            float(saved["primary_biomass"]),
            f"Y5 {arm} biomass mismatch",
        )
        close(
            float(row["best_bound"]),
            float(saved["primary_biomass"]),
            f"Y5 {arm} bound mismatch",
        )
        require(
            boolean(row["fixed_direction_floor_qualified"])
            == saved["qualified_fixed_direction_floor_witness"]
            is True,
            f"Y5 {arm} lacks its saved fixed-direction witness",
        )
        close(
            float(saved["floor"]),
            float(policy["growth_floor"]),
            f"Y5 {arm} floor mismatch",
        )
        completions = [
            stage
            for stage in summary["stages"]
            if f"/runs/{arm}/" in stage["directory"]
            and stage["outcome"] == "qualified_fixed_direction_witness"
        ]
        require(len(completions) == 1, f"Y5 {arm} must have one qualified completion")
        exact = completions[0]["independent_exact_substitution_audit"]
        require(exact["qualified"] is True, f"Y5 {arm} exact-substitution audit failed")
        close(
            float(exact["biomass"]),
            float(policy["growth_floor"]),
            f"Y5 {arm} completion floor mismatch",
        )
    return {
        "inputs": inputs,
        "changed_deltas_kj": changed,
        "threshold_kj": threshold,
        "covered_count": len(reactions),
        "changed_count": len(changed),
        "diagnostic_deltas_kj": {
            reaction: by_reaction[reaction] for reaction, _ in TARGETS
        },
        "arms": [
            {
                "arm": arm,
                "primary_biomass": float(by_arm[arm]["primary_biomass"]),
                "best_bound": float(by_arm[arm]["best_bound"]),
                "fixed_direction_floor_qualified": boolean(
                    by_arm[arm]["fixed_direction_floor_qualified"]
                ),
            }
            for arm in policy["arms"]
        ],
        "growth_floor": float(policy["growth_floor"]),
    }


def load_y6() -> dict[str, Any]:
    result = ROOT / "results/strata/yeast/membrane_policy"
    inputs = [
        result / "summary.json",
        result / "summary.csv",
        ROOT / "configs/strata/yeast/membrane_policy/pilot_policy.json",
    ]
    summary = read_json(inputs[0])
    csv_rows = read_csv(inputs[1])
    policy = read_json(inputs[2])
    require(
        summary["state"] == "passed_offline_qualification",
        "Y6 qualification incomplete",
    )
    require(
        len(summary["rows"]) == len(csv_rows) == Y6_COMPARISONS,
        "Y6 must contain four comparison rows",
    )
    require(
        summary["coverage"] == {"excluded": Y6_EXCLUDED, "retained": Y6_RETAINED},
        "Y6 coverage differs",
    )
    require(policy["expected_gibbs_rows"] == Y6_SOURCE, "Unexpected Y6 source coverage")
    require(
        policy["expected_retained_Gibbs"] == Y6_RETAINED,
        "Unexpected Y6 retained coverage",
    )
    rows = []
    for saved, row in zip(summary["rows"], csv_rows, strict=True):
        for key in ["arm", "coverage", "outcome"]:
            require(row[key] == saved[key], f"Y6 {key} differs between summary and CSV")
        for key in ["Gibbs_rows", "status"]:
            require(
                int(row[key]) == saved[key], f"Y6 {key} differs between summary and CSV"
            )
        for key in ["floor_witness", "historical", "qualified_primal"]:
            require(
                boolean(row[key]) == saved[key],
                f"Y6 {key} differs between summary and CSV",
            )
        for key in ["biomass", "best_bound"]:
            close(
                float(row[key]),
                float(saved[key]),
                f"Y6 {key} differs between summary and CSV",
            )
        require(
            saved["status"] == NATIVE_OPTIMAL and saved["qualified_primal"],
            "Y6 primary is not qualified optimal",
        )
        require(
            saved["outcome"] == "qualified_at_declared_tolerances",
            "Unexpected Y6 outcome",
        )
        require(not saved["floor_witness"], "Unexpected Y6 floor witness")
        require(
            float(saved["best_bound"]) < policy["growth_floor"],
            "Y6 bound does not rule out the floor",
        )
        require(
            abs(float(saved["biomass"])) <= policy["absolute_audit_allowance"],
            "Y6 is no longer numerical zero",
        )
        expected_coverage = Y6_SOURCE if saved["historical"] else Y6_RETAINED
        require(saved["Gibbs_rows"] == expected_coverage, "Y6 row coverage differs")
        rows.append(dict(saved))
    require(
        {(row["arm"], row["historical"]) for row in rows}
        == {
            (arm, historical) for arm in policy["arms"] for historical in [True, False]
        },
        "Y6 comparison rows are missing or duplicated",
    )
    return {
        "inputs": inputs,
        "rows": rows,
        "source_Gibbs_rows": Y6_SOURCE,
        "retained_Gibbs_rows": Y6_RETAINED,
        "excluded_Gibbs_rows": Y6_EXCLUDED,
        "growth_floor": float(policy["growth_floor"]),
    }


def save_artwork(fig: Any, output: Path, stem: str) -> list[Path]:
    output.mkdir(parents=True, exist_ok=True)
    paths = []
    for extension in ["png", "pdf", "svg"]:
        path = output / f"{stem}.{extension}"
        kwargs: dict[str, Any] = {
            "dpi": 220,
            "bbox_inches": "tight",
            "pad_inches": 0.18,
        }
        if extension == "pdf":
            kwargs["metadata"] = {"CreationDate": None, "ModDate": None}
        elif extension == "svg":
            kwargs["metadata"] = {"Date": None}
        fig.savefig(path, **kwargs)
        paths.append(path)
    return paths


def render_y5(data: dict[str, Any], plt: Any) -> tuple[Path, list[Path], str]:
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator

    output = ROOT / "figures/strata/yeast/pka_replay/reviewed"
    fig, axes = plt.subplots(
        1, 3, figsize=(13.4, 4.7), gridspec_kw={"width_ratios": [1.1, 1.45, 1.1]}
    )
    histogram_counts, _, _ = axes[0].hist(
        data["changed_deltas_kj"],
        bins=35,
        color=NEW_COLOR,
        edgecolor="white",
        linewidth=0.4,
    )
    axes[0].set_ylim(0, max(histogram_counts) * 1.22)
    axes[0].axvline(0, color="#777777", linewidth=0.8)
    axes[0].set(
        xlabel="Corrected - old mean (kJ/mol)",
        ylabel="Changed reaction count",
        title="A  Affected reaction means",
    )
    axes[0].text(
        0.98,
        0.97,
        f"{data['changed_count']:,} / {data['covered_count']:,} covered\n"
        "Only |shift| > 10⁻⁸ kJ/mol",
        ha="right",
        va="top",
        transform=axes[0].transAxes,
        fontsize=8,
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.5},
    )
    axes[0].yaxis.set_major_locator(MaxNLocator(integer=True))
    values = [data["diagnostic_deltas_kj"][reaction] for reaction, _ in TARGETS]
    positions = list(range(len(TARGETS)))
    axes[1].barh(
        positions,
        values,
        color=[FLOOR_COLOR if value < 0 else NEW_COLOR for value in values],
        height=0.55,
    )
    axes[1].scatter([0] * len(values), positions, color="#344250", s=12, zorder=3)
    axes[1].set_yticks(
        positions, [f"{label}\n{reaction}" for reaction, label in TARGETS], fontsize=8
    )
    axes[1].invert_yaxis()
    axes[1].axvline(0, color="#777777", linewidth=0.8)
    axes[1].set(
        xlabel="Mean shift (kJ/mol)",
        title="B  Prespecified diagnostics",
        xlim=(-3.5, 10.5),
    )
    for position, value in zip(positions, values, strict=True):
        axes[1].text(
            value + (0.25 if value >= 0 else -0.25),
            position,
            f"{value:+.2f}" if value else "0",
            va="center",
            ha="left" if value >= 0 else "right",
            fontsize=8,
        )
    for position, row in enumerate(data["arms"]):
        value = row["primary_biomass"]
        axes[2].bar(position, value, color=[OLD_COLOR, NEW_COLOR][position], width=0.6)
        axes[2].annotate(
            f"{value:.8f}",
            (position, value),
            xytext=(0, 7),
            textcoords="offset points",
            ha="center",
            fontsize=8,
        )
        axes[2].scatter(
            position,
            data["growth_floor"],
            marker="D",
            s=38,
            color=FLOOR_COLOR,
            edgecolor="white",
            zorder=4,
        )
    axes[2].axhline(
        data["growth_floor"], color=FLOOR_COLOR, linewidth=0.8, linestyle="--", zorder=0
    )
    axes[2].set_xticks([0, 1], ["Old sign", "Corrected sign"])
    axes[2].set(
        ylabel="Source biomass flux",
        title="C  Matched growth endpoints",
        ylim=(0, max(row["primary_biomass"] for row in data["arms"]) * 1.24),
    )
    axes[2].legend(
        handles=[
            Patch(facecolor=OLD_COLOR, label="Primary native optimum"),
            Line2D(
                [],
                [],
                linestyle="none",
                marker="D",
                color=FLOOR_COLOR,
                label="Fixed-direction witness",
            ),
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.18),
        fontsize=8,
        frameon=False,
    )
    fig.suptitle(
        "Legacy pKa correction: energy shifts without a biomass change",
        y=0.98,
        fontsize=12,
    )
    fig.subplots_adjust(left=0.055, right=0.99, bottom=0.30, top=0.85, wspace=0.75)
    fig.text(
        0.5,
        0.025,
        "Primary optima/bounds are qualified at declared tolerances. "
        "Diamonds establish existence at 0.05 only.\n"
        "The separate completions do not certify the primary maximum; "
        "growth predictions remain conditional.",
        ha="center",
        va="bottom",
        fontsize=8,
    )
    artifacts = save_artwork(fig, output, "pka_sign_replay")
    plt.close(fig)
    caption = (
        "Y5. Isolated replay of STRATA's legacy pKa-sign correction. "
        "A: histogram of the 1,226 reaction-mean shifts above 1e-8 kJ/mol, "
        "among 3,182 covered reactions; unchanged means are omitted. "
        "B: prespecified diagnostic shifts, with both methylations unchanged. "
        "C: independently qualified primary native biomass optima and separate "
        "fixed-direction witnesses at the registered floor of 0.05. "
        "Diamonds establish numerical existence at that floor, "
        "not a direction-qualified primary maximum. Source uncertainty widths "
        "and other scientific inputs remain fixed; deterministically dependent "
        "Gibbs bounds/deactivation rows are updated. No biological validation "
        "or timing comparison is implied."
    )
    return output, artifacts, caption


def render_y6(data: dict[str, Any], plt: Any) -> tuple[Path, list[Path], str]:
    from matplotlib.lines import Line2D

    output = ROOT / "figures/strata/yeast/membrane_policy/reviewed"
    fig, axes = plt.subplots(
        1, 2, figsize=(11.4, 4.7), gridspec_kw={"width_ratios": [1.0, 1.2]}
    )
    counts = [data["source_Gibbs_rows"], data["retained_Gibbs_rows"]]
    axes[0].barh([0, 1], counts, color=[OLD_COLOR, NEW_COLOR], height=0.6)
    axes[0].set_yticks([0, 1], ["Full coverage", "Published mask"])
    axes[0].invert_yaxis()
    axes[0].set(
        xlabel="Retained Gibbs reactions",
        title="A  Registered coverage change",
        xlim=(0, 3650),
    )
    for position, value in enumerate(counts):
        axes[0].text(value + 55, position, f"{value:,}", va="center", fontsize=10)
    axes[0].text(
        0.02,
        -0.20,
        f"{data['excluded_Gibbs_rows']:,} restrictions excluded",
        transform=axes[0].transAxes,
        fontsize=9,
    )
    labels = []
    for position, row in enumerate(data["rows"]):
        color = OLD_COLOR if row["historical"] else NEW_COLOR
        axes[1].scatter(
            row["biomass"], position, color=color, marker="o", s=42, zorder=3
        )
        axes[1].scatter(
            row["best_bound"],
            position,
            color="#263743",
            marker="|",
            s=105,
            linewidths=1.5,
            zorder=4,
        )
        displayed = f"{row['biomass']:.2e}" if row["biomass"] else "0"
        axes[1].annotate(
            displayed,
            (row["biomass"], position),
            xytext=(7, 6),
            textcoords="offset points",
            fontsize=8,
        )
        arm = "Marginal" if row["arm"] == "marginal_cue" else "Shared"
        labels.append(f"{arm} / {'full' if row['historical'] else 'mask'}")
    axes[1].set_yticks(range(len(labels)), labels)
    axes[1].invert_yaxis()
    axes[1].set_ylim(len(labels) - 0.55, -0.45)
    axes[1].axvline(
        data["growth_floor"], linestyle="--", color=FLOOR_COLOR, linewidth=1
    )
    axes[1].set(
        xlabel="Source biomass flux",
        title="B  Growth remains numerical zero",
        xlim=(-0.004, 0.061),
    )
    axes[1].text(
        0.98,
        0.02,
        "No witness at 0.05",
        transform=axes[1].transAxes,
        ha="right",
        va="bottom",
        fontsize=9,
    )
    fig.legend(
        handles=[
            Line2D(
                [],
                [],
                linestyle="none",
                marker="o",
                color=OLD_COLOR,
                label="Qualified primary",
            ),
            Line2D(
                [],
                [],
                linestyle="none",
                marker="|",
                color="#263743",
                markersize=9,
                label="Native upper bound",
            ),
            Line2D(
                [], [], linestyle="--", color=FLOOR_COLOR, label="Registered 0.05 floor"
            ),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.12),
        ncol=3,
        frameon=False,
        fontsize=9,
    )
    fig.suptitle(
        "Published membrane coverage policy: neither cue arm recovers growth",
        y=0.98,
        fontsize=12,
    )
    fig.subplots_adjust(left=0.14, right=0.98, bottom=0.32, top=0.84, wspace=0.64)
    fig.text(
        0.5,
        0.025,
        "All native optima/bounds lie below 0.05 at declared tolerances; "
        "no additional completion was triggered.\n"
        "Coverage changes alone are insufficient under the retained means, "
        "widths and other frozen assumptions.",
        ha="center",
        va="bottom",
        fontsize=8,
    )
    artifacts = save_artwork(fig, output, "coverage_policy")
    plt.close(fig)
    caption = (
        "Y6. Code-derived published membrane-eligibility counterfactual on "
        "frozen Y3 marginal-cue and shared-cue-box formulations. "
        "A: excluding 1,292 of 3,171 Gibbs restrictions leaves 1,879. "
        "B: qualified primary optima and native upper bounds for historical "
        "full-coverage controls and new masked arms; dots and bound markers "
        "overlap because each reported optimum equals its bound. Historical "
        "values near 2.63e-10 and masked values of zero are numerical zero. "
        "No witness at the registered floor of 0.05 exists in the saved results, "
        "and below-floor qualified bounds meant no additional floor/completion "
        "query was triggered. Means, widths, medium and surviving cue coupling "
        "remain fixed. This tests a published eligibility rule, not the full "
        "yETFL expression model or the physical correctness of every "
        "name-matched compartment; it provides no biological validation."
    )
    return output, artifacts, caption


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", choices=["both", "y5", "y6"], default="both")
    args = parser.parse_args()
    campaigns = ["y5", "y6"] if args.campaign == "both" else [args.campaign]
    data = {
        campaign: (load_y5() if campaign == "y5" else load_y6())
        for campaign in campaigns
    }
    renderer_digest = sha256(RENDERER)
    input_digests = {
        campaign: {relative(path): sha256(path) for path in saved["inputs"]}
        for campaign, saved in data.items()
    }
    original_paths = []
    for campaign in campaigns:
        name = "yeast/pka_replay" if campaign == "y5" else "yeast/membrane_policy"
        original_paths.extend(
            path
            for path in (ROOT / f"figures/strata/{name}").glob("*")
            if path.is_file()
        )
    original_digests = {relative(path): sha256(path) for path in original_paths}

    import matplotlib as mpl

    mpl.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "svg.hashsalt": "strata_reviewed_20261003",
        }
    )
    outputs = []
    for campaign in campaigns:
        saved = data[campaign]
        output, artifacts, caption = (
            render_y5(saved, plt) if campaign == "y5" else render_y6(saved, plt)
        )
        caption_path = output / "figure_caption.txt"
        caption_path.write_text(caption + "\n")
        artifacts.append(caption_path)
        displayed = {
            key: value
            for key, value in saved.items()
            if key not in {"inputs", "changed_deltas_kj"}
        }
        displayed_path = output / "displayed_data.json"
        displayed_path.write_text(
            json.dumps(displayed, indent=2, allow_nan=False) + "\n"
        )
        artifacts.append(displayed_path)
        require(
            sha256(RENDERER) == renderer_digest, "Renderer changed during rendering"
        )
        for path, digest in input_digests[campaign].items():
            require(sha256(ROOT / path) == digest, f"Saved input changed: {path}")
        for path, digest in original_digests.items():
            require(
                sha256(ROOT / path) == digest,
                f"Frozen analyzer/artwork changed: {path}",
            )
        manifest = {
            "state": "reviewed_layout_rendered_from_completed_descriptive_evidence",
            "campaign": campaign,
            "renderer": relative(RENDERER),
            "renderer_sha256": renderer_digest,
            "input_sha256": input_digests[campaign],
            "preserved_original_sha256": original_digests,
            "matplotlib_version": mpl.__version__,
            "solver_calls": 0,
            "native_matrix_reads": 0,
            "scope": (
                "Layout adaptation only; completed numerical qualifications "
                "are reused, not rerun."
            ),
            "artifacts": {relative(path): sha256(path) for path in artifacts},
        }
        manifest_path = output / "manifest.json"
        manifest_path.write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
        outputs.append(relative(manifest_path))
    print(  # noqa: T201
        json.dumps(
            {
                "reviewed_manifests": outputs,
                "solver_calls": 0,
                "native_matrix_reads": 0,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
