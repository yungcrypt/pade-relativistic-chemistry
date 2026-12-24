"""Atomic & Chemical Sector (Relativistic Potential Funnel) — Buddha's Void v6.0."""

from __future__ import annotations

import math
from .constants import (
    ALPHA_INV,
    X1_UNIVERSAL,
    X_CRIT_LAW4B,
    X_SO_LAW4B,
    Z1_UNIVERSAL,
    Z_DIRAC_HORIZON,
)


def coulomb_depth(z: float, alpha_inv: float = ALPHA_INV) -> float:
    """Dimensionless Coulomb potential depth x = Z * alpha."""
    return z / alpha_inv


def universal_z0(m: float, z1: float = Z1_UNIVERSAL) -> float:
    """Universal Crossover Scale Hierarchy: Z_0(m) = Z_1 / sqrt(m)."""
    if m <= 0:
        raise ValueError("Scaling dimension m must be positive.")
    return z1 / math.sqrt(m)


def universal_x0(m: float, x1: float = X1_UNIVERSAL) -> float:
    """Dimensionless crossover scale: x_0(m) = x_1 / sqrt(m)."""
    if m <= 0:
        raise ValueError("Scaling dimension m must be positive.")
    return x1 / math.sqrt(m)


def funnel_depth(z: float, h0: float = 1.0, z_horizon: float = Z_DIRAC_HORIZON) -> float:
    """Vertical funnel depth h(Z) = -H0 * [1 - sqrt(1 - (Z / 172)^2)]."""
    u = z / z_horizon
    if abs(u) >= 1.0:
        raise ValueError(f"Z={z} meets or exceeds Dirac horizon Z={z_horizon}.")
    return -h0 * (1.0 - math.sqrt(1.0 - u * u))


def funnel_slope(z: float, z_horizon: float = Z_DIRAC_HORIZON) -> float:
    """Dimensionless funnel slope |dh_tilde/du| = u / sqrt(1 - u^2)."""
    u = z / z_horizon
    return u / math.sqrt(1.0 - u * u)


def funnel_curvature(z: float, z_horizon: float = Z_DIRAC_HORIZON) -> float:
    """Dimensionless funnel curvature |d^2 h_tilde/du^2| = (1 - u^2)^(-3/2)."""
    u = z / z_horizon
    return (1.0 - u * u) ** (-1.5)


def law4b_spin_orbit_weight(group: int) -> float:
    """Zero-parameter topological spin-orbit closure gate w_SO(k) for k = group - 12."""
    k = group - 12
    if 1 <= k <= 3:
        return 1.0 - abs(k - 2) / 2.0
    return 0.0


def law4b_suppression_factor(
    z: float,
    group: int,
    x_crit: float = X_CRIT_LAW4B,
    x_so: float = X_SO_LAW4B,
) -> float:
    """Thresholded quartic spin-orbit suppression factor for Law 4b.

    Returns [1 + Theta(x - x_crit) * w_SO(k) * (x / x_SO)^4]^-1.
    """
    x = coulomb_depth(z)
    if x < x_crit:
        return 1.0
    w_so = law4b_spin_orbit_weight(group)
    if w_so == 0.0:
        return 1.0
    return 1.0 / (1.0 + w_so * (x / x_so) ** 4)


def non_primogenic_band_collapse_check(n: int, l: int, z: float) -> dict[str, object]:
    """Evaluate the Generalized j_- = l - 1/2 Relativistic Closure Principle (Section 8.7).

    Solid-state metallic band collapse requires:
    1. l >= 1 (spin-orbit splitting exists)
    2. Z >= Z_0(4) = 94.55 (solid-state m=4 crossover)
    3. Radial nodes n - l - 1 >= 1 (non-primogenic itinerant bandwidth condition)
    """
    radial_nodes = n - l - 1
    z_crit = universal_z0(4)
    lower_j_capacity = 2 * l if l >= 1 else 0
    is_non_primogenic = radial_nodes >= 1
    above_m4 = z >= z_crit
    triggers_band_collapse = (l >= 1) and is_non_primogenic and above_m4
    return {
        "n": n,
        "l": l,
        "Z": z,
        "radial_nodes": radial_nodes,
        "lower_j_capacity": lower_j_capacity,
        "above_m4_crossover": above_m4,
        "is_non_primogenic": is_non_primogenic,
        "triggers_metallic_band_collapse": triggers_band_collapse,
    }
