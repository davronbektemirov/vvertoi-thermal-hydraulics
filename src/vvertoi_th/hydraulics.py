"""Core pressure drop and pumping power (report 1.4)."""
from __future__ import annotations

import numpy as np

from .params import CoreParams

G_ACC = 9.81


def friction_factor_bundle(re: float, pitch_mm: float, d_rod_mm: float) -> float:
    """Friction factor for a smooth rod bundle in a triangular lattice, Eqs. (1.4.2)-(1.4.3)."""
    xi0 = (1.82 * np.log10(re) - 1.64) ** -2
    return float(xi0 * (1.1 + 0.18 * (pitch_mm / d_rod_mm - 1)))


def pressure_drop(p: CoreParams, xi_tr: float, d_h: float, rho_mean: float, rho_in: float,
                  rho_out: float, w: float, rho_w: float) -> dict[str, float]:
    """Components of the core pressure drop, Eqs. (1.4.4)-(1.4.8), in Pa."""
    dp_fric = xi_tr * p.h_core_m / d_h * rho_mean * w ** 2 / 2
    dp_acc = rho_w ** 2 * (1 / rho_out - 1 / rho_in)
    dp_lvl = rho_mean * G_ACC * p.h_core_m
    dp_loc = (((p.xi_in + p.xi_low_grid) * rho_in
               + p.n_spacers * p.xi_spacer * rho_mean
               + (p.xi_up_grid + p.xi_out) * rho_out) * w ** 2 / 2)
    return {"fric": dp_fric, "acc": dp_acc, "lvl": dp_lvl, "loc": dp_loc,
            "total": dp_fric + dp_acc + dp_lvl + dp_loc}


def pumping_power_w(dp_total: float, v_fa: float, n_fa: int, eta_pump: float) -> float:
    """Pumping power N = dP V_fa N_fa / eta, Eq. (1.4.9), in W."""
    return dp_total * v_fa * n_fa / eta_pump
