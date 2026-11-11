from __future__ import annotations

import stoika.analysis.iis as iis_pkg


def test_extract_iis_info_populates_medium_compat(monkeypatch) -> None:
    def _fake_gurobi_extraction(solver, iis_info):
        iis_info.update(
            {
                "extraction_successful": True,
                "extraction_method": "fake_gurobi_iis",
                "iis_constraints": [
                    "mass_balance_EX_glc_e",
                    "safe_osmolality_limit",
                ],
                "iis_variables": ["C_EX_glc_e_UB"],
            }
        )
        return True

    monkeypatch.setattr(iis_pkg, "try_gurobi_iis_extraction", _fake_gurobi_extraction)
    monkeypatch.setattr(iis_pkg, "try_cplex_iis_extraction", lambda solver, info: False)

    info = iis_pkg.extract_iis_info(object(), None)

    compat = info["medium_optimization_insights"]
    assert compat["primary_conflict_type"] is not None
    assert "glc" in compat["limiting_metabolites"]
    assert compat["constraint_categories"]["mass_balance"] == 1
    assert compat["constraint_categories"]["safety_constraint"] == 1
    assert isinstance(compat["actionable_recommendations"], list)
