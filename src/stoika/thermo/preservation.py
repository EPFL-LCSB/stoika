# File: src/stoika/analysis/variability_analysis/preservation.py
"""
Thermodynamic data preservation for Variable Variability Analysis.

This module ensures that existing thermodynamic calculations are not lost
when _thermo_problem_dirty flags change or when prepare_thermo_data is called.
"""

import copy
import logging
from typing import TYPE_CHECKING, Any

import pandas as pd

if TYPE_CHECKING:
    from stoika.core.thermo_model import ThermoModel

logger = logging.getLogger(__name__)


class ThermoDataPreserver:
    """
    Preserves and manages thermodynamic data during variability analysis.

    This class ensures that existing thermodynamic calculations are not lost
    when _thermo_problem_dirty flags change or when prepare_thermo_data is called.
    """

    def __init__(self, thermo_model: "ThermoModel"):
        self.model = thermo_model
        self.preserved_metabolite_thermo = {}
        self.preserved_reaction_thermo = {}
        self.preserved_bounds_data = {}

    def capture_current_state(self) -> None:
        """Capture current thermodynamic state before any modifications."""
        logger.debug(f"Capturing thermodynamic state for model '{self.model.id}'")

        # Preserve metabolite thermodynamic data
        for met in self.model.metabolites:
            if hasattr(met, "thermo") and met.thermo:
                self.preserved_metabolite_thermo[met.id] = copy.deepcopy(met.thermo)

        # Preserve reaction thermodynamic data
        for rxn in self.model.reactions:
            if hasattr(rxn, "thermo") and rxn.thermo:
                self.preserved_reaction_thermo[rxn.id] = copy.deepcopy(rxn.thermo)

        # Preserve internal thermodynamic database
        if hasattr(self.model, "_reaction_thermo"):
            self.preserved_bounds_data["_reaction_thermo"] = copy.deepcopy(
                self.model._reaction_thermo
            )
        if hasattr(self.model, "_metabolite_thermo"):
            self.preserved_bounds_data["_metabolite_thermo"] = copy.deepcopy(
                self.model._metabolite_thermo
            )

        # Preserve compartment-specific bounds
        if hasattr(self.model, "compartment_log_concentration_bounds"):
            self.preserved_bounds_data["compartment_log_concentration_bounds"] = (
                copy.deepcopy(self.model.compartment_log_concentration_bounds)
            )

        logger.info(
            f"Preserved thermodynamic data for {len(self.preserved_metabolite_thermo)} metabolites "
            f"and {len(self.preserved_reaction_thermo)} reactions"
        )

    def restore_with_vva_enhancements(self, vva_results: dict[str, Any] = None) -> None:
        """
        Restore preserved thermodynamic data while incorporating VVA-derived bounds.

        Args:
            vva_results: Dictionary containing VVA results to merge with preserved data
                        Expected format: {variable_type: {var_name: {"minimum": float, "maximum": float}}}
        """
        logger.debug(
            f"Restoring thermodynamic state with VVA enhancements for model '{self.model.id}'"
        )

        # Restore metabolite thermodynamic data with VVA enhancements
        for met in self.model.metabolites:
            if met.id in self.preserved_metabolite_thermo:
                # Start with preserved data
                restored_thermo = copy.deepcopy(
                    self.preserved_metabolite_thermo[met.id]
                )

                # Add VVA-derived LC bounds if available
                if vva_results and "log_concentration" in vva_results:
                    lc_var_name = f"LC_{met.id}"
                    if lc_var_name in vva_results["log_concentration"]:
                        lc_data = vva_results["log_concentration"][lc_var_name]

                        # Handle both dict format {"minimum": x, "maximum": y} and list format [x, y]
                        if isinstance(lc_data, dict):
                            if "minimum" in lc_data and "maximum" in lc_data:
                                restored_thermo["fva_lc_min"] = lc_data["minimum"]
                                restored_thermo["fva_lc_max"] = lc_data["maximum"]
                                logger.debug(
                                    f"Enhanced {met.id} with VVA LC bounds: [{lc_data['minimum']}, {lc_data['maximum']}]"
                                )
                        elif isinstance(lc_data, (list, tuple)) and len(lc_data) >= 2:
                            restored_thermo["fva_lc_min"] = lc_data[0]
                            restored_thermo["fva_lc_max"] = lc_data[1]
                            logger.debug(
                                f"Enhanced {met.id} with VVA LC bounds: {lc_data}"
                            )
                        else:
                            logger.warning(
                                f"Invalid LC data format for {met.id}: {lc_data}"
                            )

                met.thermo = restored_thermo

        # Restore reaction thermodynamic data with VVA enhancements
        for rxn in self.model.reactions:
            if rxn.id in self.preserved_reaction_thermo:
                # Start with preserved data
                restored_thermo = copy.deepcopy(self.preserved_reaction_thermo[rxn.id])

                # Add VVA-derived DG bounds if available
                if vva_results:
                    if "dg_actual" in vva_results:
                        dg_var_name = f"DG_{rxn.id}"
                        if dg_var_name in vva_results["dg_actual"]:
                            dg_data = vva_results["dg_actual"][dg_var_name]

                            # Handle both dict format {"minimum": x, "maximum": y} and list format [x, y]
                            if isinstance(dg_data, dict):
                                if "minimum" in dg_data and "maximum" in dg_data:
                                    restored_thermo["fva_dg_actual_min"] = dg_data[
                                        "minimum"
                                    ]
                                    restored_thermo["fva_dg_actual_max"] = dg_data[
                                        "maximum"
                                    ]
                                    logger.debug(
                                        f"Enhanced {rxn.id} with VVA DG_actual bounds: [{dg_data['minimum']}, {dg_data['maximum']}]"
                                    )
                            elif (
                                isinstance(dg_data, (list, tuple)) and len(dg_data) >= 2
                            ):
                                restored_thermo["fva_dg_actual_min"] = dg_data[0]
                                restored_thermo["fva_dg_actual_max"] = dg_data[1]
                                logger.debug(
                                    f"Enhanced {rxn.id} with VVA DG_actual bounds: {dg_data}"
                                )
                            else:
                                logger.warning(
                                    f"Invalid DG_actual data format for {rxn.id}: {dg_data}"
                                )

                    if "dg_std" in vva_results:
                        dgstd_var_name = f"DGSTD_{rxn.id}"
                        if dgstd_var_name in vva_results["dg_std"]:
                            dgstd_data = vva_results["dg_std"][dgstd_var_name]

                            # Handle both formats
                            dgstd_min, dgstd_max = None, None
                            if isinstance(dgstd_data, dict):
                                if "minimum" in dgstd_data and "maximum" in dgstd_data:
                                    dgstd_min = dgstd_data["minimum"]
                                    dgstd_max = dgstd_data["maximum"]
                            elif (
                                isinstance(dgstd_data, (list, tuple))
                                and len(dgstd_data) >= 2
                            ):
                                dgstd_min = dgstd_data[0]
                                dgstd_max = dgstd_data[1]
                            else:
                                logger.warning(
                                    f"Invalid DGSTD data format for {rxn.id}: {dgstd_data}"
                                )
                                continue

                            if dgstd_min is not None and dgstd_max is not None:
                                # Update standard Gibbs energy with tighter bounds
                                new_mean = (dgstd_min + dgstd_max) / 2.0
                                new_unc = max(0, (dgstd_max - dgstd_min) / 2.0)

                                current_mean = restored_thermo.get(
                                    "dG_prime_o_r", float("nan")
                                )
                                current_unc = restored_thermo.get(
                                    "dG_prime_o_r_unc", float("nan")
                                )

                                # Only update if VVA provides tighter bounds
                                if pd.isna(current_unc) or new_unc < current_unc:
                                    restored_thermo["dG_prime_o_r"] = new_mean
                                    restored_thermo["dG_prime_o_r_unc"] = new_unc
                                    logger.debug(
                                        f"Enhanced {rxn.id} with VVA DGSTD: mean={new_mean:.3g}, unc={new_unc:.3g}"
                                    )

                rxn.thermo = restored_thermo

        # Restore internal thermodynamic databases
        if "compartment_log_concentration_bounds" in self.preserved_bounds_data:
            self.model.compartment_log_concentration_bounds = copy.deepcopy(
                self.preserved_bounds_data["compartment_log_concentration_bounds"]
            )

        if "_reaction_thermo" in self.preserved_bounds_data:
            # Merge preserved reaction thermo with any new VVA data
            for rxn_id, preserved_data in self.preserved_bounds_data[
                "_reaction_thermo"
            ].items():
                if rxn_id not in self.model._reaction_thermo:
                    self.model._reaction_thermo[rxn_id] = copy.deepcopy(preserved_data)
                else:
                    # Update existing with preserved values, keeping any new VVA-derived bounds
                    existing_data = self.model._reaction_thermo[rxn_id]
                    for key, value in preserved_data.__dict__.items():
                        if (
                            not hasattr(existing_data, key)
                            or getattr(existing_data, key) is None
                        ):
                            setattr(existing_data, key, value)

        if "_metabolite_thermo" in self.preserved_bounds_data:
            # Merge preserved metabolite thermo
            for met_id, preserved_data in self.preserved_bounds_data[
                "_metabolite_thermo"
            ].items():
                if met_id not in self.model._metabolite_thermo:
                    self.model._metabolite_thermo[met_id] = copy.deepcopy(
                        preserved_data
                    )

        logger.info(
            f"Restored and enhanced thermodynamic data for model '{self.model.id}'"
        )
