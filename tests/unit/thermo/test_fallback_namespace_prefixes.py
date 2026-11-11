"""Every prefix in ``_FALLBACK_NAMESPACES`` must name a real eQuilibrator registry.

WHY THIS EXISTS. ``_FALLBACK_NAMESPACES`` maps the key a model writes into
``met.annotation`` to the prefix eQuilibrator's cache knows that registry by.
The two are not the same string for every namespace -- ``kegg.compound`` maps to
``kegg`` -- and nothing checked that the right-hand column was real.

``("seed.compound", "seed.compound")`` shipped for as long as the fallback has
existed. ``seed.compound`` is not a registry, so ``cc.get_compound()`` returned
``None`` for every ModelSEED accession ever passed to it. The SEED route
resolved 0/662 on *Lactobacillus apis* -- identical to doing nothing -- and the
failure was invisible because a miss is indistinguishable from "this model has
no SEED annotations". Fixed 2026-08-10 to ``("seed.compound", "seed")``.

A wrong prefix cannot fail loudly: ``_fallback_resolve_compound`` catches broadly
and moves to the next namespace, because eQuilibrator raises on a malformed
accession and that has to be survivable. So the only way to catch this class of
bug is to assert the prefixes against the installed cache, which is what this
does.
"""

from __future__ import annotations

import pytest

from stoika.thermo.equilibrator import _FALLBACK_NAMESPACES

#: One accession per namespace for a compound every registry carries. ATP
#: everywhere except HMDB, where the cache stores the LEGACY five-digit form --
#: ``HMDB00538`` resolves and the modern ``HMDB0000538`` does not. That is a real
#: trap for any model annotated from a current HMDB export and is recorded in
#: ``_FALLBACK_NAMESPACES``' own comment.
KNOWN_ACCESSION: dict[str, str] = {
    "kegg.compound": "C00002",
    "metanetx.chemical": "MNXM3",
    "bigg.metabolite": "atp",
    "chebi": "CHEBI:30616",
    "hmdb": "HMDB00538",
    "seed.compound": "cpd00002",
}


@pytest.fixture(scope="module")
def cc():
    """The installed ComponentContribution, or skip.

    The compound cache is ~1.4 GB and gitignored, so this cannot run on a clone
    that has not synced it. Skipping is correct -- the alternative is a test that
    fails for everyone without the data and gets deleted.
    """
    pytest.importorskip("equilibrator_api")
    pytest.importorskip("equilibrator_cache")
    from equilibrator_api import ComponentContribution
    from equilibrator_cache import create_compound_cache_from_zenodo

    try:
        return ComponentContribution(ccache=create_compound_cache_from_zenodo())
    except Exception as exc:  # noqa: BLE001 - any cache failure is a skip, not a fail
        pytest.skip(f"eQuilibrator compound cache unavailable: {exc.__class__.__name__}")


def test_every_declared_namespace_has_a_known_accession() -> None:
    """The table above must cover the list, so a new namespace cannot dodge the check."""
    declared = {key for key, _prefix in _FALLBACK_NAMESPACES}
    missing = declared - set(KNOWN_ACCESSION)
    assert not missing, (
        f"namespace(s) {sorted(missing)} were added to _FALLBACK_NAMESPACES with no "
        f"accession here, so nothing verifies their prefix is a real registry. Add one."
    )


@pytest.mark.parametrize(("annotation_key", "prefix"), _FALLBACK_NAMESPACES)
def test_declared_prefix_resolves_a_known_compound(cc, annotation_key: str, prefix: str) -> None:
    """``prefix:accession`` must return a compound. This is the seed.compound bug."""
    accession = KNOWN_ACCESSION[annotation_key]
    compound = cc.get_compound(f"{prefix}:{accession}")
    assert compound is not None, (
        f"_FALLBACK_NAMESPACES maps annotation key '{annotation_key}' to prefix "
        f"'{prefix}', but '{prefix}:{accession}' resolves to None. That prefix is "
        f"not a registry eQuilibrator knows, so this namespace resolves NOTHING, "
        f"for any model, silently -- _fallback_resolve_compound catches and moves "
        f"on, and a miss looks exactly like a model that carries no such "
        f"annotation. Check the registry names on any compound: "
        f"sorted({{i.registry.namespace for i in compound.identifiers}})."
    )


def test_seed_prefix_is_seed_not_seed_compound(cc) -> None:
    """Pin the specific regression, both directions, so it cannot come back."""
    assert cc.get_compound("seed:cpd00002") is not None, (
        "'seed' stopped resolving; the installed cache may have renamed the registry."
    )
    assert cc.get_compound("seed.compound:cpd00002") is None, (
        "'seed.compound' now resolves. If eQuilibrator added that registry the "
        "comment in _FALLBACK_NAMESPACES is stale, but do NOT revert the prefix "
        "without re-measuring: it scored 0/662 on L. apis when it shipped."
    )
    assert dict(_FALLBACK_NAMESPACES)["seed.compound"] == "seed"
