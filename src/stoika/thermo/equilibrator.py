"""Build stoika thermo-data dicts from eQuilibrator (Component Contribution).

Produces the same dict shape that ``stoika.io.thermodb_importer.load_thermodb_to_dict``
returns and that ``ThermoModel.load_thermo_data_from_dict`` consumes, so the
two producers are interchangeable at the integration point.

Successor to the legacy ``pytfa.thermo.equilibrator`` module, with four
substantive bug fixes against that source:

1. **No double Legendre transformation**. The legacy code called
   ``cc.dG0_prime(PhasedReaction(sparse={compound: 1}))`` which already
   returns the pH/ionic-strength-transformed ΔG'°. stoika then applied
   *another* Legendre transform on top in ``calculate_transformed_dgf_metabolite``,
   double-counting the corrections. We use ``cc.standard_dg_formation(compound)``
   instead, which returns the **untransformed formation energy of the major
   microspecies at pH 7**, at I = 0 — the input convention stoika's
   transformation layer expects.

   This docstring previously said "the untransformed species-A reference ΔGf°
   … and the species's reference protonation state". That was wrong, and the
   error was consequential: "species A" is the *most deprotonated* form within
   a pH window, which is the reference the historic pKa-ladder transform
   assumes. eQuilibrator's is the *major* species at pH 7, which is a
   different state. ``component_contribution/predict.py::standard_dgf`` says so
   in its own first line. ``scripts/legacy_comparison/run_mebook_validation.py``
   recorded the mismatch and deferred it; the microspecies transform below is
   the resolution, because it anchors on the same major species the value is
   quoted for. ``nH_std`` is likewise the major species' proton count (it is
   read off ``atom_bag``), while ``charge_std`` comes from the *cobra*
   metabolite — so the stored ``(charge_std, nH_std)`` pair mixes two sources
   and is only self-consistent by coincidence. The microspecies path needs
   neither.
2. ``charge_std`` is read from the cobra metabolite's ``.charge`` attribute
   rather than left ``None`` (``ThermoModel`` rejects null ``charge_reference``).
3. Module-level singleton ``ccache`` replaced with a locally-constructed
   cache so the function is thread-safe and recomputable in tests.
4. The legacy iterated ``map_cobra_metabolites`` output as if its keys were
   ``Compound`` objects; the actual return type is ``Dict[str, Compound]``
   keyed by ``cobra.Metabolite.id``. This module iterates ``.items()`` correctly.
"""

from __future__ import annotations

from collections import Counter
import logging
import math
from typing import TYPE_CHECKING, Any

from stoika.thermo.cc_basis import (
    VECTOR_NOT_ATTEMPTED,
    VECTOR_OK,
    VECTOR_UNAVAILABLE,
    VECTOR_UNDECOMPOSABLE,
    encode_sparse_vector,
)
from stoika.thermo.microspecies import (
    MICROSPECIES_NOT_ATTEMPTED,
    MICROSPECIES_OK,
    encode_microspecies,
    source_provenance,
)
from stoika.utils.numerics import BIGM_DG

if TYPE_CHECKING:
    import cobra

logger = logging.getLogger(__name__)
logger.addHandler(logging.NullHandler())


THERMO_DB_NAME: str = "eQuilibrator"
THERMO_DB_UNITS: str = "kj/mol"
ERROR_NIL: str = "Nil"


def build_thermo_data_from_equilibrator(
    model: cobra.Model,
    *,
    p_h: float = 7.5,
    ionic_strength_m: float = 0.25,
    p_mg: float = 3.0,
    temperature_k: float = 298.15,
    rmse_inf_kj: float = 1.0e5,
) -> dict[str, Any]:
    """Build a stoika-compatible thermo-data dict from a cobra model.

    Each unique metabolite resolved by eQuilibrator's compound cache contributes
    one entry keyed by the cobra metabolite ID. Metabolites that fail to resolve
    or fail Component Contribution prediction are still emitted (with
    ``error != "Nil"`` and ``deltaGf_std = BIGM_DG``) so downstream warnings
    surface them; ``ThermoModel`` already treats such entries as "data present
    but unusable" and excludes them from reaction-level constraints.

    Parameters
    ----------
    model:
        cobra Model whose metabolites carry annotation namespaces eQuilibrator
        recognises (``kegg.compound``, ``chebi``, ``hmdb``, ``bigg.metabolite``,
        ``inchikey``, ``inchi``, ``metanetx.chemical``, ``seed.compound``, ...).
    p_h, ionic_strength_m, p_mg:
        Informational only. Stamped into the output for caller record-keeping;
        not used in the computation. The stored ΔGf° values are those of each
        compound's major microspecies at pH 7 and are condition-independent;
        stoika's downstream ``calculate_transformed_dgf_metabolite``
        applies the Legendre + Debye–Hückel transformation using the model's
        per-compartment pH / ionic strength and the model's pMg. In particular
        ``p_mg`` here does **not** set the pMg the transform runs at — that is
        ``ThermoModel.p_mg``, default
        ``stoika.thermo.microspecies.DEFAULT_P_MG``.
    temperature_k:
        Temperature in Kelvin set on the ``ComponentContribution`` object.
        eQuilibrator's formation-energy training is at 298.15 K; passing a
        different temperature here changes only how downstream calls that
        *do* use ``cc.temperature`` (none in this builder) would behave.
    rmse_inf_kj:
        kJ/mol scaling applied to the infinite-uncertainty eigenvalues of the
        Component Contribution covariance matrix when collapsing
        ``(sigma_fin, sigma_inf)`` into a single scalar uncertainty.
        eQuilibrator default 1e5.

    Returns
    -------
    dict[str, Any]
        Dict with keys ``{"name", "units", "cues", "conditions", "cc_basis",
        "microspecies_source", "metabolites"}``; the ``metabolites`` value is
        itself a dict ``{cobra_met_id: entry}``.

        ``cc_basis`` is the Component-Contribution provenance block. Each
        metabolite entry additionally carries ``cc_compound_vector`` (the
        sparse CC vector ``x``) and ``cc_vector_status``. See
        ``stoika.thermo.cc_basis`` for why ``x`` is stored rather than
        ``L_c·x``, and why the provenance block is not optional.

        ``microspecies_source`` is the matching provenance block for the
        per-metabolite ``microspecies`` table and ``microspecies_status``.
        Metabolites that carry a table are transformed by
        ``stoika.thermo.microspecies``; those that do not fall back to the
        legacy pKa ladder, and ``microspecies_status`` says which of "the
        source has none" / "never asked" / "lookup failed" applies. Both
        blocks are ``None`` when nothing of their kind was obtained, because a
        provenance block no stored row was written against would be worse than
        none.
    """
    from equilibrator_api import Q_, ComponentContribution
    from equilibrator_cache import create_compound_cache_from_zenodo
    from equilibrator_cache.compatibility import map_cobra_metabolites

    ccache = create_compound_cache_from_zenodo()
    cc = ComponentContribution(
        rmse_inf=Q_(rmse_inf_kj, "kJ/mol"),
        ccache=ccache,
    )
    cc.temperature = Q_(temperature_k, "K")

    preprocessor = _resolve_preprocessor(cc)
    expected_dim = _expected_vector_dim(preprocessor)

    met_id_to_compound = map_cobra_metabolites(ccache, list(model.metabolites))
    cobra_lookup = {met.id: met for met in model.metabolites}

    metabolites: dict[str, dict[str, Any]] = {}
    failure_reasons: Counter[str] = Counter()
    vector_status_counts: Counter[str] = Counter()
    microspecies_status_counts: Counter[str] = Counter()
    success = 0

    for met in model.metabolites:
        compound = met_id_to_compound.get(met.id)
        if compound is None:
            # eQuilibrator's map_cobra_metabolites tries a single identifier per metabolite and
            # misses compounds that ARE in the cache under another namespace. Fall back to a direct
            # multi-namespace get_compound across ALL the metabolite's annotations before giving up
            # — a pure-eQuilibrator coverage gain (recovers ~100% of annotated "failed" mets).
            compound = _fallback_resolve_compound(cc, met)
        if compound is None:
            failure_reasons["unresolved_compound"] += 1
            vector_status_counts[VECTOR_NOT_ATTEMPTED] += 1
            microspecies_status_counts[MICROSPECIES_NOT_ATTEMPTED] += 1
            metabolites[met.id] = _failed_entry(
                met, reason="unresolved_compound"
            )
            continue

        # The compound vector and the microspecies table are both independent
        # of charge and of whether the formation-energy prediction succeeded,
        # so they are fetched for every resolved compound and attached to
        # placeholder entries too.
        vector, vector_status = _compound_vector(preprocessor, compound, expected_dim)
        vector_status_counts[vector_status] += 1
        microspecies, microspecies_status = encode_microspecies(compound)
        microspecies_status_counts[microspecies_status] += 1

        entry, error = _entry_from_compound(
            cobra_met=cobra_lookup[met.id],
            compound=compound,
            cc=cc,
            rmse_inf_kj=rmse_inf_kj,
            cc_vector=vector,
            cc_vector_status=vector_status,
            microspecies=microspecies,
            microspecies_status=microspecies_status,
        )
        if error == ERROR_NIL:
            success += 1
        else:
            failure_reasons[error] += 1
        metabolites[met.id] = entry

    total = len(model.metabolites)
    breakdown = ", ".join(f"{k}={v}" for k, v in failure_reasons.items()) or "none"
    logger.info(
        "eQuilibrator thermo build: %d/%d metabolites successful (failures: %s)",
        success,
        total,
        breakdown,
    )
    logger.info(
        "Component-Contribution vectors: %s",
        ", ".join(f"{k}={v}" for k, v in sorted(vector_status_counts.items())) or "none",
    )
    logger.info(
        "Microspecies tables: %s",
        ", ".join(f"{k}={v}" for k, v in sorted(microspecies_status_counts.items()))
        or "none",
    )

    return {
        "name": THERMO_DB_NAME,
        "units": THERMO_DB_UNITS,
        "cues": {},
        "conditions": {
            "p_h": p_h,
            "ionic_strength_m": ionic_strength_m,
            "p_mg": p_mg,
            "temperature_k": temperature_k,
            "rmse_inf_kj": rmse_inf_kj,
            "note": (
                "Informational. Values are the untransformed ΔGf° of each "
                "compound's major microspecies at pH 7 (condition-independent); "
                "stoika applies the Legendre + Debye–Hückel transform "
                "downstream using compartment conditions and the model's pMg, "
                "so p_h / ionic_strength_m / p_mg recorded here do NOT govern "
                "the transform. rmse_inf_kj is the exception: it is a real "
                "build parameter and the correlated-uncertainty layer must "
                "reuse the same value."
            ),
        },
        "cc_basis": _basis_provenance_or_none(vector_status_counts),
        "microspecies_source": (
            source_provenance(microspecies_status_counts, p_mg_build=p_mg)
            if microspecies_status_counts.get(MICROSPECIES_OK)
            else None
        ),
        "metabolites": metabolites,
    }


def _resolve_preprocessor(cc: Any) -> Any:
    """Reach the ``Preprocessor`` that owns ``get_compound_vector``.

    ``ComponentContribution`` holds it at ``.predictor.preprocess``. Reusing
    that instance rather than constructing a second one keeps ``L_c`` /
    ``L_inf`` identical to the ones behind the σ values in the same build, and
    avoids re-reading the 68 MB ``cc_params.npz``.
    """
    try:
        preprocessor = cc.predictor.preprocess
    except AttributeError:
        logger.warning(
            "ComponentContribution exposes no .predictor.preprocess; compound "
            "vectors will be recorded as %r.",
            VECTOR_UNAVAILABLE,
        )
        return None
    if not hasattr(preprocessor, "get_compound_vector"):
        logger.warning(
            "CC preprocessor has no get_compound_vector(); compound vectors "
            "will be recorded as %r.",
            VECTOR_UNAVAILABLE,
        )
        return None
    return preprocessor


def _expected_vector_dim(preprocessor: Any) -> int | None:
    """Length every stored ``x`` must have, or ``None`` if it cannot be established.

    Taken from the basis whose provenance this build is about to write, so the
    check and the claim cannot drift apart. Falls back to the live
    preprocessor's own ``Nc + Ng`` if the parameter file is unreadable.
    """
    from stoika.thermo.cc_basis import load_cc_basis

    try:
        return int(load_cc_basis().dim)
    except Exception as exc:  # noqa: BLE001 — cc_params.npz unavailable
        logger.debug(
            "could not read the CC basis dimension (%s); falling back to the "
            "live preprocessor's Nc + Ng",
            exc.__class__.__name__,
        )
    try:
        return int(preprocessor.Nc) + int(preprocessor.Ng)
    except Exception:  # noqa: BLE001
        logger.warning(
            "compound-vector length cannot be validated: neither the CC basis "
            "nor the preprocessor reports a dimension."
        )
        return None


def _compound_vector(
    preprocessor: Any, compound: Any, expected_dim: int | None = None
) -> tuple[dict[str, list[float]] | None, str]:
    """Fetch and sparse-encode a compound's Component-Contribution vector ``x``.

    Returns ``(sparse_vector_or_None, status)``. The three outcomes are kept
    distinguishable on purpose:

    * ``ok`` — CC has a representation and it is stored.
    * ``undecomposable`` — CC has *no* representation for this compound: it is
      neither in the training set nor group-decomposable. Recording this is not
      the same as recording nothing, because it is the reason its σ is missing.
    * ``unavailable`` — the lookup itself could not run.
    """
    if preprocessor is None:
        return None, VECTOR_UNAVAILABLE
    try:
        x = preprocessor.get_compound_vector(compound)
    except Exception as exc:  # noqa: BLE001 — eQuilibrator raises broadly
        logger.debug(
            "get_compound_vector failed for compound %s (%s)",
            getattr(compound, "id", "?"),
            exc.__class__.__name__,
        )
        return None, VECTOR_UNAVAILABLE
    if x is None:
        return None, VECTOR_UNDECOMPOSABLE
    try:
        import numpy as np

        arr = np.asarray(x, dtype=float).ravel()
    except (TypeError, ValueError) as exc:
        logger.debug(
            "compound vector for %s is not a numeric array (%s)",
            getattr(compound, "id", "?"),
            exc.__class__.__name__,
        )
        return None, VECTOR_UNAVAILABLE
    if expected_dim is not None and arr.size != expected_dim:
        # A vector of the wrong length cannot be indexed against L_c / L_inf.
        # Storing it would be the exact silent-mismatch failure the provenance
        # block exists to prevent, so refuse it here.
        logger.warning(
            "compound vector for %s has length %d, expected %d; not stored.",
            getattr(compound, "id", "?"),
            arr.size,
            expected_dim,
        )
        return None, VECTOR_UNAVAILABLE
    return encode_sparse_vector(arr), VECTOR_OK


def _basis_provenance_or_none(
    vector_status_counts: Counter[str],
) -> dict[str, Any] | None:
    """The ``cc_basis`` block, or ``None`` when no vector could be obtained.

    Writing a provenance block that no stored vector was actually built against
    would be worse than writing none: it is the mismatch this block exists to
    catch.
    """
    if not vector_status_counts.get(VECTOR_OK):
        logger.warning(
            "No Component-Contribution vector was obtained for any metabolite; "
            "omitting the cc_basis provenance block."
        )
        return None
    from stoika.thermo.cc_basis import basis_provenance

    try:
        return basis_provenance()
    except Exception:  # noqa: BLE001 — cc_params.npz unavailable
        logger.exception(
            "Could not read the Component-Contribution basis provenance; "
            "omitting the cc_basis block."
        )
        return None


def _identifier_strings(compound: Any) -> list[str]:
    """Render eQuilibrator ``CompoundIdentifier`` ORM rows as ``namespace:accession``.

    The raw objects are SQLAlchemy entities that JSON-serialise to nothing
    useful; callers want the canonical string form.
    """
    out: list[str] = []
    for ident in compound.identifiers or []:
        registry = getattr(ident, "registry", None)
        namespace = getattr(registry, "namespace", None) if registry else None
        accession = getattr(ident, "accession", None)
        if namespace and accession:
            out.append(f"{namespace}:{accession}")
        elif accession:
            out.append(str(accession))
    return out


# Annotation namespace -> eQuilibrator get_compound() registry prefix, in
# resolution priority. The two columns differ on purpose: the left is the key a
# model writes into ``met.annotation``, the right is what eQuilibrator's cache
# calls that registry, and they are not the same string for every namespace.
# Measured on the installed cache, the registries carried by one compound are:
# bigg.metabolite, chebi, hmdb, kegg, metacyc.compound, metanetx.chemical,
# reactome, sabiork.compound, seed, synonyms.
#
# ``seed.compound`` -> ``seed`` FIXED 2026-08-10. The prefix used to read
# ``seed.compound``, which is not a registry, so ``get_compound()`` returned
# ``None`` for every ModelSEED accession ever passed to it -- the SEED fallback
# has never resolved a single compound. Verified both ways on the installed
# cache (``seed:cpd00002`` -> Compound(id=6); ``seed.compound:cpd00002`` ->
# ``None``) and measured on Lactobacillus apis, where the seed route scored
# 0/662, identical to doing nothing at all. This entry is LAST in priority and
# previously always missed, so the fix is monotone: it can only turn a miss into
# a hit, never change a compound another namespace already resolved.
#
# ``kegg.compound`` -> ``kegg`` is the same shape and was already right.
#
# ACCESSION FORMAT is a separate trap and is not fixable here: the cache stores
# HMDB in the legacy five-digit form, so ``hmdb:HMDB00538`` hits while the
# modern ``hmdb:HMDB0000538`` misses. A model carrying current HMDB identifiers
# fails this namespace silently and falls through to the next.
_FALLBACK_NAMESPACES: list[tuple[str, str]] = [
    ("kegg.compound", "kegg"),
    ("metanetx.chemical", "metanetx.chemical"),
    ("bigg.metabolite", "bigg.metabolite"),
    ("chebi", "chebi"),
    ("hmdb", "hmdb"),
    ("seed.compound", "seed"),
]


def _fallback_resolve_compound(cc: Any, met: cobra.Metabolite) -> Any:
    """Resolve a metabolite to an eQuilibrator Compound by trying get_compound() across ALL of
    its annotation namespaces (not just the one map_cobra_metabolites picked). Returns the first
    hit, or None. Pure eQuilibrator — only the lookup breadth changes, not the data source."""
    ann = getattr(met, "annotation", None) or {}
    for ann_key, prefix in _FALLBACK_NAMESPACES:
        vals = ann.get(ann_key)
        if not vals:
            continue
        for v in (vals if isinstance(vals, (list, tuple)) else [vals]):
            try:
                compound = cc.get_compound(f"{prefix}:{v}")
            except Exception:  # noqa: BLE001 — eQuilibrator raises broadly on bad accessions
                compound = None
            if compound is not None:
                return compound
    return None


def _failed_entry(met: cobra.Metabolite, *, reason: str) -> dict[str, Any]:
    """Construct a placeholder entry for a metabolite eQuilibrator couldn't resolve."""
    return {
        "id": met.id,
        "name": getattr(met, "name", None) or met.id,
        "deltaGf_std": BIGM_DG,
        "deltaGf_err": BIGM_DG,
        "error": reason,
        "struct_cues": None,
        # No eQuilibrator Compound resolved, so neither a vector nor a
        # microspecies table was ever asked for.
        "cc_compound_vector": None,
        "cc_vector_status": VECTOR_NOT_ATTEMPTED,
        "microspecies": None,
        "microspecies_status": MICROSPECIES_NOT_ATTEMPTED,
        "pKa": [],
        "charge_std": met.charge,
        "nH_std": None,
        "formula": getattr(met, "formula", None),
        "mass_std": None,
        "other_names": None,
    }


def _entry_from_compound(
    *,
    cobra_met: cobra.Metabolite,
    compound: Any,
    cc: Any,
    rmse_inf_kj: float,
    cc_vector: dict[str, list[float]] | None = None,
    cc_vector_status: str = VECTOR_UNAVAILABLE,
    microspecies: list[dict[str, Any]] | None = None,
    microspecies_status: str = MICROSPECIES_NOT_ATTEMPTED,
) -> tuple[dict[str, Any], str]:
    """Build a metabolite thermo entry from an eQuilibrator Compound.

    Calls ``cc.standard_dg_formation(compound)`` to get the **untransformed**
    ΔGf° of the compound's major microspecies at pH 7 (I = 0) — the input
    convention stoika's transformation layer expects. Combines
    ``sigma_fin`` (finite covariance) and ``sigma_inf`` (out-of-model
    eigenvalues, scaled by ``rmse_inf_kj``) into a single scalar uncertainty by
    quadrature of L2 norms.

    Returns the entry dict and an error tag (``"Nil"`` on success, otherwise a
    short reason string used for the per-build failure summary).
    """
    atom_bag = compound.atom_bag or {}
    n_h = int(atom_bag.get("H", 0))

    charge_std = cobra_met.charge
    if charge_std is None:
        error = "missing_charge"
        return (
            _placeholder_entry(
                cobra_met,
                compound,
                n_h,
                error,
                cc_vector,
                cc_vector_status,
                microspecies,
                microspecies_status,
            ),
            error,
        )

    try:
        mu, sigma_fin, sigma_inf = cc.standard_dg_formation(compound)
    except Exception as exc:  # noqa: BLE001 — eQuilibrator raises a wide range
        logger.warning(
            "%s: eQuilibrator ΔGf° prediction failed (%s)",
            cobra_met.id,
            exc.__class__.__name__,
        )
        error = "prediction_failed"
        return (
            _placeholder_entry(
                cobra_met,
                compound,
                n_h,
                error,
                cc_vector,
                cc_vector_status,
                microspecies,
                microspecies_status,
            ),
            error,
        )

    if mu is None or (isinstance(mu, float) and math.isnan(mu)):
        error = "no_formation_estimate"
        return (
            _placeholder_entry(
                cobra_met,
                compound,
                n_h,
                error,
                cc_vector,
                cc_vector_status,
                microspecies,
                microspecies_status,
            ),
            error,
        )

    delta_g_kj = float(mu)
    delta_g_err_kj = _scalarize_uncertainty(sigma_fin, sigma_inf, rmse_inf_kj)

    return (
        {
            "id": cobra_met.id,
            "name": getattr(cobra_met, "name", None) or cobra_met.id,
            "deltaGf_std": delta_g_kj,
            "deltaGf_err": delta_g_err_kj,
            "error": ERROR_NIL,
            "struct_cues": None,
            "cc_compound_vector": cc_vector,
            "cc_vector_status": cc_vector_status,
            # The authoritative protonation/magnesiation data. ``pKa`` beside
            # it is eQuilibrator's own annotation field, which eQuilibrator
            # never reads; it is kept so the legacy ladder stays reproducible
            # on this data, not because the transform uses it.
            "microspecies": microspecies,
            "microspecies_status": microspecies_status,
            "pKa": list(compound.dissociation_constants or []),
            "charge_std": int(charge_std),
            "nH_std": n_h,
            "formula": compound.formula or getattr(cobra_met, "formula", None),
            "mass_std": float(compound.mass) if compound.mass is not None else None,
            "other_names": _identifier_strings(compound) or None,
        },
        ERROR_NIL,
    )


def _scalarize_uncertainty(
    sigma_fin: Any, sigma_inf: Any, rmse_inf_kj: float
) -> float:
    """Collapse eQuilibrator's vector uncertainties into a single kJ/mol scalar.

    ``sigma_fin`` is the L2 norm of the finite-component covariance row;
    ``sigma_inf`` is scaled by ``rmse_inf_kj`` to express the out-of-model
    contribution. The two combine by quadrature.
    """
    fin_norm = 0.0
    inf_norm = 0.0
    if sigma_fin is not None:
        fin_norm = float(_vector_norm(sigma_fin))
    if sigma_inf is not None:
        inf_norm = float(_vector_norm(sigma_inf)) * rmse_inf_kj
    return math.sqrt(fin_norm * fin_norm + inf_norm * inf_norm)


def _vector_norm(vec: Any) -> float:
    """L2 norm of a numpy array or any iterable of floats."""
    try:
        import numpy as np

        return float(np.linalg.norm(np.asarray(vec, dtype=float)))
    except (ImportError, ValueError, TypeError):
        return math.sqrt(sum(float(x) ** 2 for x in vec))


def _placeholder_entry(
    cobra_met: cobra.Metabolite,
    compound: Any,
    n_h: int,
    error: str,
    cc_vector: dict[str, list[float]] | None = None,
    cc_vector_status: str = VECTOR_UNAVAILABLE,
    microspecies: list[dict[str, Any]] | None = None,
    microspecies_status: str = MICROSPECIES_NOT_ATTEMPTED,
) -> dict[str, Any]:
    """Placeholder entry for a resolved compound whose ΔG'° prediction failed."""
    return {
        "id": cobra_met.id,
        "name": getattr(cobra_met, "name", None) or cobra_met.id,
        "deltaGf_std": BIGM_DG,
        "deltaGf_err": BIGM_DG,
        "error": error,
        "struct_cues": None,
        "cc_compound_vector": cc_vector,
        "cc_vector_status": cc_vector_status,
        "microspecies": microspecies,
        "microspecies_status": microspecies_status,
        "pKa": list(compound.dissociation_constants or []),
        "charge_std": cobra_met.charge,
        "nH_std": n_h,
        "formula": compound.formula or getattr(cobra_met, "formula", None),
        "mass_std": float(compound.mass) if compound.mass is not None else None,
        "other_names": _identifier_strings(compound) or None,
    }
