"""Padé [0/2] Relativistic Chemistry & Geometry-Universal Catalysis core package."""
from .constants import load_master_parameters, ALPHA_INV, Z1_UNIVERSAL, X1_UNIVERSAL
from .atomic import (
    coulomb_depth, universal_z0, universal_x0, funnel_depth, funnel_slope,
    funnel_curvature, law4b_spin_orbit_weight, law4b_suppression_factor,
    non_primogenic_band_collapse_check,
)
from .co_arising import co_arising_response, atomic_x0_pade
