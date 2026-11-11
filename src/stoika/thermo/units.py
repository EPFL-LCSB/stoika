# src/stoika/thermo/units.py
"""
Defines physical constants and unit-related information for thermodynamic calculations.
"""

import math

# --- Physical Constants ---
# Gas constant in kJ/(mol*K)
R_GAS_KJ_PER_MOL_K: float = 8.31446261815324e-3

# Faraday constant in C/mol (Coulombs per mole), then to kJ/(V*mol)
# F_raw = 96485.33212 C/mol. 1 J = 1 C*V. So F = 96.48533212 kJ/(V*mol)
FARADAY_KJ_PER_VOLT_MOL: float = 96.48533212

# Natural logarithm of 10
STANDARD_LN10: float = math.log(10)

# --- Default Thermodynamic Conditions ---
# Default temperature in Kelvin (25°C or 298.15 K)
DEFAULT_TEMPERATURE_K: float = 298.15

# Default log concentration bounds (natural log of Molar concentrations)
# ln(1e-6 M) = -13.815510557964274  (1 µM)
DEFAULT_MIN_LOG_CONCENTRATION_LN_M: float = math.log(1e-6)
# ln(1e-1 M) =  -2.3025850929940455 (0.1 M)
DEFAULT_MAX_LOG_CONCENTRATION_LN_M: float = math.log(1e-1)


# --- Debye-Hückel Parameters (for 298.15K, water) ---
# B_param from Alberty's book (Table 4.1 or Table 3.1),
# units (L/mol)^1/2 or (kg/mol)^1/2 depending on context
# For concentrations in mol/L, B is often given as 1.6 (L/mol)^1/2 (Alberty)
# or 0.3286 (Angstrom^-1 * (L/mol)^1/2) * ion_radius_Angstrom
# The `1.6` value is often used as `B_dot * a_0`
# where `a_0` is an effective ion size parameter.
# The `B` in `(1 + B * sqrt(I))` from the textbook (Table 7.3)
# is given as `0.3286 (L/mol)^1/2 Angstrom^-1`.
# The `alpha_s * B` term in the denominator:
# if alpha_s (hydrated diameter) is ~4.87 Angstroms,
# then alpha_s * B = 4.87 * 0.3286 = ~1.6.
# So, the DEBYE_HUCKEL_B_PARAM = 1.6 represents this composite term.
DEBYE_HUCKEL_B_PARAM: float = (
    1.6  # Unit: (L/mol)^1/2, effectively. Represents (alpha_s * B_table)
)

# Factor A_gamma from Alberty Table 3.1 (for water at 298.15K) is ~0.51 (L/mol)^1/2
# A_GAMMA_REF_29815K: float = 0.5106 # (L/mol)^1/2 or (kg/mol)^-1/2

# --- Unit Conversions ---
JOULES_PER_CAL: float = 4.184
KJ_PER_KCAL: float = 4.184  # Number of kJ in 1 kcal.
