"""
config.py
Configuration and constants for Drell-Yan Cross-Section Analysis.
"""

import math
import numpy as np
from rich.console import Console
from rich.table import Table

# ==========================================
# Roadset-Specific Files & PoT
# ==========================================
ROADSETS = ["RS62", "RS67", "RS70"]

ACCEPTANCE_FILES = {
    "RS62": "/root/github/e906-development/src/NewAcceptanceCorrection/RS62/acceptance_mass_xF_unfolding.root",
    "RS67": "/root/github/e906-development/src/NewAcceptanceCorrection/RS67/acceptance_mass_xF_unfolding.root",
    "RS70": "/root/github/e906-development/src/NewAcceptanceCorrection/RS70/acceptance_mass_xF_unfolding.root",
}

EFFICIENCY_NPZ_FILES = {
    "LH2": {
        "RS62": "/root/github/e906-development/src/xsec_pT_mass/Run_3_only/global_efficiency_curves/rs62_lh2_eff_D1.npz",
        "RS67": "/root/github/e906-development/src/xsec_pT_mass/Run_3_only/global_efficiency_curves/rs67_lh2_eff_D1.npz",
        "RS70": "/root/github/e906-development/src/xsec_pT_mass/Run_3_only/global_efficiency_curves/rs70_lh2_eff_D1.npz",
    },
    "LD2": {
        "RS62": "/root/github/e906-development/src/xsec_pT_mass/Run_3_only/global_efficiency_curves/rs62_ld2_eff_D1.npz",
        "RS67": "/root/github/e906-development/src/xsec_pT_mass/Run_3_only/global_efficiency_curves/rs67_ld2_eff_D1.npz",
        "RS70": "/root/github/e906-development/src/xsec_pT_mass/Run_3_only/global_efficiency_curves/rs70_ld2_eff_D1.npz",
    },
    "Flask": {
        "RS62": "/root/github/e906-development/src/xsec_pT_mass/Run_3_only/global_efficiency_curves/rs62_avg_eff_D1.npz",
        "RS67": "/root/github/e906-development/src/xsec_pT_mass/Run_3_only/global_efficiency_curves/rs67_avg_eff_D1.npz",
        "RS70": "/root/github/e906-development/src/xsec_pT_mass/Run_3_only/global_efficiency_curves/rs70_avg_eff_D1.npz",
    },
}

POT_LH2_BY_RS = {
    "RS62": 5.636259e+16,
    "RS67": 1.61122e+17,
    "RS70": 1.785745e+16,
}

POT_LD2_BY_RS = {
    "RS62": 1.175207e+16,
    "RS67": 7.69364e+16,
    "RS70": 8.686861e+15,
}

POT_FLASK_BY_RS = {
    "RS62": 2.516071e+16,
    "RS67": 3.66242e+16,
    "RS70": 3.84128e+15,
}

# ==========================================
# Physics Constants
# ==========================================
PROTONS_ON_TARGET_LH2 = sum(POT_LH2_BY_RS.values())
PROTONS_ON_TARGET_LD2 = sum(POT_LD2_BY_RS.values())
PROTONS_ON_TARGET_FLASK = sum(POT_FLASK_BY_RS.values())

LH2_TARGET_DENSITY_MOL_CM2 = 3.5966
LD2_TARGET_DENSITY_MOL_CM2 = 8.0431

LH2_TARGET_LENGTH_CM = 50.8
LD2_TARGET_LENGTH_CM = 50.8

LH2_TARGET_DENSITY_MOL_CM3 = 0.0708
LD2_TARGET_DENSITY_MOL_CM3 = 0.163

AVOGADRO_CONSTANT = 6.022e23
NUCLEONS_PER_NUCLEUS_LH2 = 1.008
NUCLEONS_PER_NUCLEUS_LD2 = 2.014

NUCLEAR_INTERACTION_LENGTH_LH2_GPERCM2 = 52.0
NUCLEAR_INTERACTION_LENGTH_LD2_GPERCM2 = 54.7

TARGET_THICKNESS_THD = 0.1084
TARGET_THICKNESS_THH = 3.5966
THD_THH_RATIO = TARGET_THICKNESS_THD / TARGET_THICKNESS_THH

# ==========================================
# Derived Normalizations
# ==========================================
val_exp_LH2 = -(LH2_TARGET_LENGTH_CM * LH2_TARGET_DENSITY_MOL_CM3) / NUCLEAR_INTERACTION_LENGTH_LH2_GPERCM2
BEAM_ATTENUATION_LH2 = (NUCLEAR_INTERACTION_LENGTH_LH2_GPERCM2 / (LH2_TARGET_DENSITY_MOL_CM3 * LH2_TARGET_LENGTH_CM)) * (1.0 - math.exp(val_exp_LH2))

val_exp_LD2 = -(LD2_TARGET_LENGTH_CM * LD2_TARGET_DENSITY_MOL_CM3) / NUCLEAR_INTERACTION_LENGTH_LD2_GPERCM2
BEAM_ATTENUATION_LD2 = (NUCLEAR_INTERACTION_LENGTH_LD2_GPERCM2 / (LD2_TARGET_DENSITY_MOL_CM3 * LD2_TARGET_LENGTH_CM)) * (1.0 - math.exp(val_exp_LD2))

GLOBAL_CONSTANT_LH2 = (NUCLEONS_PER_NUCLEUS_LH2 * 1e33) / (
    LH2_TARGET_DENSITY_MOL_CM2 * AVOGADRO_CONSTANT * PROTONS_ON_TARGET_LH2 * BEAM_ATTENUATION_LH2
)

GLOBAL_CONSTANT_LD2 = (NUCLEONS_PER_NUCLEUS_LD2 * 1e33) / (
    LD2_TARGET_DENSITY_MOL_CM2 * AVOGADRO_CONSTANT * PROTONS_ON_TARGET_LD2 * BEAM_ATTENUATION_LD2
)

FLASK_NORM_LH2 = PROTONS_ON_TARGET_LH2 / PROTONS_ON_TARGET_FLASK
FLASK_NORM_LD2 = PROTONS_ON_TARGET_LD2 / PROTONS_ON_TARGET_FLASK
LH2_TO_LD2_NORM = THD_THH_RATIO * (PROTONS_ON_TARGET_LD2 / PROTONS_ON_TARGET_LH2)

# ==========================================
# Kinematic Bins
# ==========================================
MASS_BINS = np.array([4.2, 4.5, 4.8, 5.1, 5.4, 5.7, 6.0, 6.3, 6.6, 6.9, 7.5, 8.7], dtype=float)
PT_BINS = np.array([0., 0.32, 0.49, 0.63, 0.77, 0.95, 1.18, 1.8], dtype=float)

def print_physics_constants():
    """Renders a colorful terminal table displaying the initialized physics constants."""
    console = Console()
    table = Table(title="Drell-Yan Physics Constants & Normalizations", header_style="bold magenta")
    
    table.add_column("Parameter", style="cyan", justify="right")
    table.add_column("Value", style="green", justify="left")

    table.add_row("Total PoT LH2", f"{PROTONS_ON_TARGET_LH2:.4e}")
    table.add_row("Total PoT LD2", f"{PROTONS_ON_TARGET_LD2:.4e}")
    table.add_row("Total PoT Flask", f"{PROTONS_ON_TARGET_FLASK:.4e}")
    for rs in ROADSETS:
        table.add_row(f"Acceptance File ({rs})", ACCEPTANCE_FILES[rs])
    for target, rs_map in EFFICIENCY_NPZ_FILES.items():
        for rs, npz_path in rs_map.items():
            table.add_row(f"Eff Curve NPZ ({target} - {rs})", npz_path)
    table.add_row("Global Constant LH2 (w/o pT width)", f"{GLOBAL_CONSTANT_LH2:.4e}")
    table.add_row("Global Constant LD2 (w/o pT width)", f"{GLOBAL_CONSTANT_LD2:.4e}")
    table.add_row("Flask Norm LH2", f"{FLASK_NORM_LH2:.4f}")
    table.add_row("Flask Norm LD2", f"{FLASK_NORM_LD2:.4f}")
    table.add_row("LH2 to LD2 Norm", f"{LH2_TO_LD2_NORM:.4f}")

    console.print(table)