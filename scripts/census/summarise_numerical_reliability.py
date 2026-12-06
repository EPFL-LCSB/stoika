#!/usr/bin/env python3
"""S1 Appendix Section 5.9: the two populations and the genome-scale question table.

Reads ``questions.tsv`` and ``summary.json`` written by
``analyze_numerical_reliability.py --questions`` and writes four tables:

* ``populations.tsv``: questions by population, scale and decision type.
  Population A counts a question as checked only by exact or analytic
  evidence (722 checked: 621 confirmed, 94 contradicted, 7 unresolved);
  population B accepts any independent route (771 checked: 649, 112, 10);
  population C accepts exact evidence only.
* ``checked_questions.tsv``: every question checked by some route, with its
  model or family, outcome per population and source records.
* ``population_difference.tsv``: the questions checked by some route but not
  by exact or analytic evidence (in B, not in A).
* ``genome_min_infeasibility_questions.tsv``: the whole-genome minimum and
  infeasibility questions (26; 13 of them checked).

Standard library only; starts no solver. Usage::

    python scripts/census/analyze_numerical_reliability.py --data-root data/archive --out-dir OUT --questions
    python scripts/census/summarise_numerical_reliability.py OUT
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

OUTCOMES = ["CONFIRMED", "CONTRADICTED", "UNRESOLVED", "NOT-CHECKED"]
SCALES = ["constructed control", "small reference (iJN1462 uptake, 12 counted)", "E. coli core model",
          "genome background, restricted counted pool", "whole genome"]
DTYPES = ["reaction_exclusion", "union_closure", "minimum_bound", "infeasibility"]
POPULATIONS = (("A_exact_or_analytic", "outcome_exact_or_analytic"), ("B_any_route", "outcome_any_route"),
               ("C_exact_only", "outcome_exact_only"))
CHECKED_COLS = ["question_key", "model", "scale", "decision_type", "floor_class", "original_numerical_decision",
                "independent_evidence_type", "final_classification_any_route",
                "classification_exact_or_analytic", "in_722_population", "in_771_population",
                "source_record_ids", "source_record_files", "check_evidence"]
GENOME_COLS = ["question_key", "decision_type", "outcome_any_route", "best_route_any", "outcome_exact_or_analytic",
               "record_ids", "episodes", "numerical_decision_first_record"]


def write_tsv(path: Path, header: list[str], rows: list[list]) -> None:
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def counts(rows: list[dict], field: str) -> dict:
    c = Counter(r[field] for r in rows)
    out = {o.lower().replace("-", "_"): c[o] for o in OUTCOMES}
    out["checked"] = c["CONFIRMED"] + c["CONTRADICTED"] + c["UNRESOLVED"]
    out["total_questions"] = len(rows)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("folder", type=Path, help="output folder of analyze_numerical_reliability.py --questions")
    ap.add_argument("--out-dir", type=Path, default=None, help="where the tables go (default: the same folder)")
    args = ap.parse_args(argv)
    out = args.out_dir or args.folder
    out.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader((args.folder / "questions.tsv").open(), delimiter="\t"))
    summary = json.loads((args.folder / "summary.json").read_text())
    name_of = {digest: name for name, digest in summary["family_digests"].items()}

    def model_of(r: dict) -> str:
        key0 = json.loads(r["question_key"])[0]
        return name_of.get(key0, key0)

    counted = [r for r in rows if r["text_only"] == "False"]

    table = []
    for pop, field in POPULATIONS:
        for scale in SCALES + ["ALL"]:
            for dtype in DTYPES + ["ALL"]:
                sel = [r for r in counted if scale in ("ALL", r["scale"]) and dtype in ("ALL", r["decision_type"])]
                if sel:
                    c = counts(sel, field)
                    table.append([pop, scale, dtype, c["checked"], c["confirmed"], c["contradicted"],
                                  c["unresolved"], c["not_checked"], c["total_questions"]])
    write_tsv(out / "populations.tsv", ["population", "scale", "decision_type", "checked", "confirmed",
                                         "contradicted", "unresolved", "not_checked", "total_questions"], table)

    checked = []
    for r in rows:
        if r["outcome_any_route"] == "NOT-CHECKED":
            continue
        text_only = r["text_only"] == "True"
        checked.append([r["question_key"], model_of(r),
                        r["scale"] + (" [TEXT-ONLY: excluded from all counts]" if text_only else ""),
                        r["decision_type"], r["floor_class"], r["numerical_decision_first_record"],
                        r["best_route_any"], r["outcome_any_route"], r["outcome_exact_or_analytic"],
                        not text_only and r["outcome_exact_or_analytic"] != "NOT-CHECKED", not text_only,
                        r["record_ids"], r["source_records"], r["checks_detail"]])
    write_tsv(out / "checked_questions.tsv", CHECKED_COLS, checked)

    difference = [[r["question_key"], model_of(r), r["scale"], r["decision_type"], r["floor_class"],
                   r["numerical_decision_first_record"], r["best_route_any"], r["outcome_any_route"],
                   r["outcome_exact_or_analytic"], r["record_ids"], r["source_records"]]
                  for r in counted
                  if r["outcome_exact_or_analytic"] == "NOT-CHECKED" and r["outcome_any_route"] != "NOT-CHECKED"]
    write_tsv(out / "population_difference.tsv", CHECKED_COLS[:9] + ["source_record_ids", "source_record_files"],
              difference)

    genome = [r for r in counted
              if r["scale"] == "whole genome" and r["decision_type"] in ("minimum_bound", "infeasibility")]
    write_tsv(out / "genome_min_infeasibility_questions.tsv", GENOME_COLS, [[r[c] for c in GENOME_COLS] for r in genome])

    headline = {
        "population_A_exact_or_analytic": counts(counted, "outcome_exact_or_analytic"),
        "population_B_any_route": counts(counted, "outcome_any_route"),
        "population_C_exact_only": counts(counted, "outcome_exact_only"),
        "population_A_checked_by_scale": {s: counts([r for r in counted if r["scale"] == s],
                                                    "outcome_exact_or_analytic")["checked"] for s in SCALES},
        "whole_genome_any_route": counts([r for r in counted if r["scale"] == "whole genome"], "outcome_any_route"),
        "whole_genome_min_infeasibility_questions": counts(genome, "outcome_any_route"),
        "in_B_not_in_A": len(difference),
        "text_only_questions_excluded": len(rows) - len(counted),
    }
    (out / "populations_summary.json").write_text(json.dumps(headline, indent=1) + "\n")
    print(json.dumps(headline, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
