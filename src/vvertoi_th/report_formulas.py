"""Closed-form profiles exactly as printed in the report (coefficients rounded), z in metres.

Used only to overlay the report's curves on the recomputed ones (section 6).
"""
from __future__ import annotations

import numpy as np

K = 0.8  # the report writes cos(0.8 z) for cos(pi z / H_eff)


def t_coolant(z: np.ndarray) -> np.ndarray:
    """Eq. after (1.2.7): 314.9 + 17.8 sin(0.8 z)."""
    return 314.9 + 17.8 * np.sin(K * np.asarray(z))


def t_wall_1ph(z: np.ndarray) -> np.ndarray:
    """Outer cladding, single phase: 314.9 + 17.8 sin + 30.32 cos."""
    z = np.asarray(z)
    return 314.9 + 17.8 * np.sin(K * z) + 30.32 * np.cos(K * z)


def t_clad_in(z: np.ndarray) -> np.ndarray:
    """Inner cladding: 314.9 + 17.8 sin + 73.22 cos."""
    z = np.asarray(z)
    return 314.9 + 17.8 * np.sin(K * z) + 73.22 * np.cos(K * z)


def t_fuel(z: np.ndarray) -> np.ndarray:
    """Fuel centre: 314.9 + 17.8 sin + 1531.82 cos."""
    z = np.asarray(z)
    return 314.9 + 17.8 * np.sin(K * z) + 1531.82 * np.cos(K * z)
