"""Conservative promotion of independently checked numerical negative evidence."""
from __future__ import annotations


def qualify_absence(first: dict, second: dict) -> dict:
    """Require matching queries, distinct engines, and no audited counterexample.

    Agreement is numerical corroboration, not an exact mixed-integer proof.
    Time limits and missing evidence leave the queried components unresolved.
    """
    query = first.get("query_sha256")
    if not query or query != second.get("query_sha256"):
        raise ValueError("different or unspecified mathematical queries")
    if not first.get("solver") or not second.get("solver") or first["solver"] == second["solver"]:
        raise ValueError("distinct solver engines are required")
    counterexample = any(record.get("valid_membership") for record in (first, second))
    negatives = [record.get("status") == "infeasible" for record in (first, second)]
    conflict = counterexample and any(negatives)
    return {"qualified": bool(all(negatives) and not counterexample),
            "conflict": bool(conflict), "query_sha256": query,
            "scope": "Matching independently compiled queries; agreement of two floating-point solver engines",
            "reason": "audited counterexample" if counterexample else
                      "two independent infeasibility decisions" if all(negatives) else
                      "independent negative check unresolved"}
