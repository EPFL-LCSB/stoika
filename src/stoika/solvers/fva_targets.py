"""What a variability target *is*, when it is not a single column.

A variability task travels to a worker process as a string, and until now that
string was always a column name: the worker looked it up with ``getVarByName``
and made it the objective. That holds for every representation with a net flux
column -- ``signed_net``, ``explicit_net`` -- and fails silently for the one
that has none.

THE COMPACT TFA REPRESENTATION HAS NO NET FLUX COLUMN. It carries ``F_<rxn>``
and ``R_<rxn>`` and defines the net flux as their difference, so asking it for
the envelope of ``<rxn>`` looked up a name that does not exist. Every such
target was skipped, every interval came back ``[None, None]``, and because the
skip was a warning rather than an error the run still reported success -- on
iJO1366, 100 of 100 flux intervals were empty while the record claimed 200
solver calls. Preprocessing hid it further by filling a third of the envelopes
analytically, so the panel showed data and the data was inference.

So a target is a LINEAR COMBINATION of columns, carrying the label it should be
reported under. A bare column name still means itself with coefficient one, so
every existing caller and every existing record is unaffected.
"""

from __future__ import annotations

#: Record separator. Not printable, not legal in a column name, and distinct
#: from the "\x1f" the persistent-chunk worker already uses to join ids.
SEP = "\x1e"


def encode(label: str, terms: list[tuple[float, str]]) -> str:
    """``("R1", [(1, "F_R1"), (-1, "R_R1")])`` -> one transportable token."""
    if not terms:
        raise ValueError(f"target {label!r} has no terms")
    if SEP in label or any(SEP in n for _, n in terms):
        raise ValueError("column names must not contain the record separator")
    return SEP.join([label] + [f"{c!r}:{n}" for c, n in terms])


def decode(token: str) -> tuple[str, list[tuple[float, str]]]:
    """Inverse of :func:`encode`; a plain name decodes to itself, weight 1."""
    if SEP not in token:
        return token, [(1.0, token)]
    label, *rest = token.split(SEP)
    terms = []
    for part in rest:
        coeff, _, name = part.partition(":")
        terms.append((float(coeff), name))
    return label, terms


def label_of(token: str) -> str:
    """The id a result should be filed under."""
    return token.split(SEP, 1)[0] if SEP in token else token


def build_objective(worker_model, token: str):
    """The Gurobi expression for ``token``, or ``None`` if a column is absent.

    Returning ``None`` is how a worker says "this target is not in this model";
    the caller decides whether that is a skip or a refusal. It is never a zero
    objective, which would silently report the bounds of nothing.
    """
    import gurobipy as gp

    _, terms = decode(token)
    coeffs, variables = [], []
    for coeff, name in terms:
        v = worker_model.getVarByName(name)
        if v is None:
            return None
        coeffs.append(float(coeff))
        variables.append(v)
    return gp.LinExpr(coeffs, variables)


def net_flux_target(reaction_id: str, column_names) -> str | None:
    """Resolve one flux target against the columns a problem actually has.

    Returns the token to send to a worker, or ``None`` if this problem cannot
    express the net flux of this reaction at all -- which is a refusal, not a
    skip.
    """
    if reaction_id in column_names:
        return reaction_id
    fwd, rev = f"F_{reaction_id}", f"R_{reaction_id}"
    if fwd in column_names and rev in column_names:
        return encode(reaction_id, [(1.0, fwd), (-1.0, rev)])
    if fwd in column_names:
        return encode(reaction_id, [(1.0, fwd)])
    return None
