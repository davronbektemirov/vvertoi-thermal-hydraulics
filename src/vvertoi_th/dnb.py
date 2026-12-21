"""Margin to departure from nucleate boiling (report 1.3)."""
from __future__ import annotations

import numpy as np

Array = np.ndarray


def steam_quality(z: Array, h_in: float, n_fa: int, n_rods: int, g: float, h_eff: float,
                  h_core: float, q0: float, h_sat: float, r: float) -> Array:
    """Relative enthalpy x(z) = (i(z) - i_sat)/r, Eqs. (1.3.1)-(1.3.2). Negative = sub-cooled."""
    amp = n_fa * n_rods / g * h_eff * q0 / np.pi
    i = h_in + amp * (np.sin(np.pi * h_core / (2 * h_eff)) + np.sin(np.pi * np.asarray(z) / h_eff))
    return (i - h_sat) / r


def critical_flux_bezrukov(x: Array, p_mpa: float, rho_w: float) -> Array:
    """Critical heat flux, Bezrukov correlation, Eq. (1.3.5), in MW/m^2.

    q_cr = 0.795 (1-x)^n (rho w)^m (1 - 0.0185 p),  n = 0.105 p - 0.5,  m = 0.311 (1-x) - 0.127.
    """
    x = np.asarray(x)
    n = 0.105 * p_mpa - 0.5
    m = 0.311 * (1 - x) - 0.127
    return 0.795 * (1 - x) ** n * rho_w ** m * (1 - 0.0185 * p_mpa)


def dnb_margin(q_cr_mw: Array, q_f_w: Array) -> tuple[float, int]:
    """Minimum ratio q_cr/q_F along the rod and the index where it occurs (K_zap, Eq. 1.3.4)."""
    ratio = q_cr_mw * 1e6 / np.maximum(q_f_w, 1e-9)
    ratio = np.where(q_f_w > 1e3, ratio, np.inf)   # ignore the ends where q_F -> 0
    i = int(np.argmin(ratio))
    return float(ratio[i]), i
