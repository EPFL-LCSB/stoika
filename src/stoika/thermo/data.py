# src/stoika/thermo/data.py
"""
Dataclasses for storing thermodynamic data associated with metabolites and reactions.
These primarily store the *input* data. Transformed values will be calculated.
"""

from dataclasses import dataclass, field
from typing import Any

from stoika.utils.numerics import BIGM_DG  # Using BIGM_DG for default bounds

DEFAULT_DG_UNCERTAINTY_KJ_PER_MOL: float = 1.0  # Placeholder


# src/stoika/thermo/data.py
# ... (imports and MetaboliteThermoData definition with lowercase attributes) ...
# ... (DEFAULT_DG_UNCERTAINTY_KJ_PER_MOL) ...


@dataclass
class MetaboliteThermoData:
    # ... (attributes are dg0_f, dg0_f_uncertainty, pkas as per MyPy errors) ...
    id: str
    dg0_f: float | None = field(default=None)
    dg0_f_uncertainty: float | None = field(default=None)
    num_protons_reference: int | None = field(default=None)
    charge_reference: int | None = field(default=None)
    pkas: list[float] = field(default_factory=list)
    formula: str | None = field(default=None)
    mass: float | None = field(default=None)
    custom_data: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:  # Added return type
        if self.dg0_f is None:
            self.dg0_f = BIGM_DG
        if self.dg0_f_uncertainty is None:
            self.dg0_f_uncertainty = (
                DEFAULT_DG_UNCERTAINTY_KJ_PER_MOL if self.dg0_f != BIGM_DG else BIGM_DG
            )


@dataclass
class ReactionThermoData:
    id: str
    # Use lowercase for consistency with MetaboliteThermoData
    dg_prime_o_r: float | None = field(default=None)
    dg_prime_o_r_uncertainty: float | None = field(default=None)
    is_calculated: bool = field(default=False)
    calculation_details: str | None = field(default=None)
    custom_data: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:  # Added return type
        if self.dg_prime_o_r is None:
            self.dg_prime_o_r = BIGM_DG
        if self.dg_prime_o_r_uncertainty is None:
            self.dg_prime_o_r_uncertainty = (
                DEFAULT_DG_UNCERTAINTY_KJ_PER_MOL
                if self.dg_prime_o_r != BIGM_DG
                else BIGM_DG
            )
