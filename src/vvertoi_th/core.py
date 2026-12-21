"""Core thermal calculation: power shape, coolant heat-up, heat transfer, temperatures (report 1.2).

Coordinate ``z`` is measured from the core mid-plane, ``-H/2 <= z <= H/2`` (metres).
Linear power of the hottest rod:  q_l(z) = q0 * cos(pi z / H_eff).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from iapws import IAPWS97
from scipy.optimize import brentq

from .params import CoreParams

K0 = 273.15
Array = np.ndarray


# ----------------------------------------------------------------- power and flow --------
def thermal_power_w(p: CoreParams) -> float:
    """Reactor thermal power Q = W_el / eta_gross, Eq. (1.2.1), in W."""
    return p.w_el_mw * 1e6 / p.eta_gross_used


def effective_height(h: float, k_z: float) -> float:
    """Extrapolated core height H_eff from  K_z sin(x) = x,  x = pi H / (2 H_eff).

    Follows from Eq. (1.2.4): K_z = H / integral(cos(pi z/H_eff)) over [-H/2, H/2].
    """
    x = brentq(lambda t: k_z * np.sin(t) - t, 1e-3, np.pi / 2)  # Technique: scipy root finding
    return float(np.pi * h / (2.0 * x))


def peak_linear_power(p: CoreParams, q_th_w: float) -> float:
    """Maximum linear heat rate of the hottest rod q0, Eq. (1.2.3), in W/m."""
    return q_th_w * p.k_r * p.k_z / (p.n_fa * p.n_rods * p.h_core_m)


def mean_cp(p: CoreParams) -> float:
    """Integral-mean heat capacity (h_out - h_in)/(T_out - T_in), Eq. (1.2.5), in J/(kg K)."""
    return (p.h_out_j_kg - p.h_in_j_kg) / (p.t_out_c - p.t_in_c)


def mass_flow(p: CoreParams, q_th_w: float) -> float:
    """Coolant mass flow through the core G = Q/(h_out - h_in), Eq. (1.2.6), in kg/s."""
    return q_th_w / (p.h_out_j_kg - p.h_in_j_kg)


# ------------------------------------------------------------------ coolant heat-up ------
def coolant_temperature(z: Array, p: CoreParams, q0: float, g: float, cp: float,
                        h_eff: float, amp_k: float | None = None) -> Array:
    """Coolant temperature along the hottest channel, Eq. (1.2.7), in deg C.

    T(z) = T_in + A [ sin(pi H /(2 H_eff)) + sin(pi z / H_eff) ],
    A = N_fa N_rods q0 H_eff / (pi G cp)   (the integral of cos gives H_eff/pi).
    ``amp_k`` overrides A; the report's printed value is 17.8 K.
    """
    if amp_k is None:
        amp_k = p.n_fa * p.n_rods * q0 * h_eff / (np.pi * g * cp)
    s0 = np.sin(np.pi * p.h_core_m / (2.0 * h_eff))
    return p.t_in_c + amp_k * (s0 + np.sin(np.pi * np.asarray(z) / h_eff))


# --------------------------------------------------------------- water properties --------
def coolant_props(t_c: float, p_mpa: float) -> dict[str, float]:
    """Water properties from IAPWS-IF97 at (T, p)."""
    w = IAPWS97(T=t_c + K0, P=p_mpa)
    return {"lam": w.k, "mu": w.mu, "pr": w.Prandt, "rho": w.rho, "cp": w.cp * 1e3,
            "h": w.h * 1e3}


def saturation(p_mpa: float) -> dict[str, float]:
    """Saturation temperature, enthalpy of liquid and latent heat at pressure p."""
    liq, vap = IAPWS97(P=p_mpa, x=0), IAPWS97(P=p_mpa, x=1)
    return {"t_sat": liq.T - K0, "h_liq": liq.h * 1e3, "r": (vap.h - liq.h) * 1e3}


# ------------------------------------------------------------------- flow geometry -------
@dataclass(frozen=True)
class FlowGeometry:
    """Cross-section areas (m^2) and hydraulic diameter (m) of one fuel assembly."""

    f_cell: float
    f_rods: float
    f_gt: float
    f_cool: float
    perimeter: float
    d_h: float


def flow_geometry(p: CoreParams) -> FlowGeometry:
    """Eqs. (1.2.8)-(1.2.13). The assembly cell is a hexagon of area a^2 sqrt(3)/2."""
    mm2 = 1e-6
    f_cell = p.fa_size_mm ** 2 * np.sqrt(3) / 2 * mm2
    f_rods = p.n_rods * np.pi * p.d_rod_mm ** 2 / 4 * mm2
    f_gt = p.n_gt * np.pi * p.d_gt_mm ** 2 / 4 * mm2
    f_cool = f_cell - f_rods - f_gt
    perim = (p.n_rods * np.pi * p.d_rod_mm + p.n_gt * np.pi * p.d_gt_mm) * 1e-3
    return FlowGeometry(f_cell, f_rods, f_gt, f_cool, perim, 4 * f_cool / perim)


# ----------------------------------------------------------------- heat transfer ---------
def reynolds(g: float, n_fa: int, geo: FlowGeometry, mu: float) -> float:
    """Re = G d_h / (N_fa F_cool mu), Eq. (1.2.14)."""
    return g * geo.d_h / (n_fa * geo.f_cool * mu)


def nusselt_petukhov(re: float, pr: float) -> float:
    """Petukhov-Kirillov correlation for a rod bundle, Eqs. (1.2.15)-(1.2.17)."""
    xi = (1.82 * np.log10(re) - 1.64) ** -2
    k = 1.0 + 900.0 / re
    return (xi / 8 * re * pr) / (k + 12.7 * np.sqrt(xi / 8) * (pr ** (2 / 3) - 1))


def nusselt_dittus_boelter(re: float, pr: float) -> float:
    """Nu = 0.023 Re^0.8 Pr^0.4, Eq. (1.2.18)."""
    return 0.023 * re ** 0.8 * pr ** 0.4


def alpha_single_phase(re: float, pr: float, lam: float, d_h: float) -> dict[str, float]:
    """Heat-transfer coefficients (W/m^2 K) from both correlations and their mean."""
    a1 = nusselt_petukhov(re, pr) * lam / d_h
    a2 = nusselt_dittus_boelter(re, pr) * lam / d_h
    return {"a1": a1, "a2": a2, "mean": 0.5 * (a1 + a2)}


# --------------------------------------------------------------- wall temperatures -------
def heat_flux(z: Array, q0: float, h_eff: float, d_rod_m: float) -> Array:
    """Surface heat flux of the hottest rod q_F(z) = q0 cos(pi z/H_eff) / (pi d), W/m^2."""
    return q0 * np.cos(np.pi * np.asarray(z) / h_eff) / (np.pi * d_rod_m)


def wall_temperature(z: Array, t_liq: Array, q_f: Array, alpha: float, t_sat: float,
                     a_boil: float = 9.0, m_boil: float = 2.0 / 3.0) -> dict[str, Array]:
    """Outer cladding temperature with surface boiling, Eqs. (1.2.19)-(1.2.24).

    Single-phase: T_w = T_liq + q_F/alpha.  Where this exceeds T_sat the heat is carried by
    convection q_conv = alpha (T_sat - T_liq) plus boiling; the two are merged with
    alpha_tp = sqrt(alpha_conv^2 + alpha_boil^2).
    """
    t_1ph = t_liq + q_f / alpha
    boiling = t_1ph > t_sat                                    # Technique: boolean masking
    a_boil_z = a_boil * np.maximum(q_f, 0.0) ** m_boil
    a_tp = np.sqrt(alpha ** 2 + a_boil_z ** 2)
    t_boil = t_sat + (q_f - alpha * (t_sat - t_liq)) / a_tp
    return {"t_1ph": t_1ph, "t_wall": np.where(boiling, t_boil, t_1ph), "boiling": boiling}


def boiling_interval(z: Array, t_1ph: Array, t_sat: float) -> tuple[float, float] | None:
    """Boundaries of the surface-boiling zone: roots of T_1ph(z) = T_sat (None if no boiling)."""
    f = np.asarray(t_1ph) - t_sat
    idx = np.where(np.diff(np.sign(f)) != 0)[0]
    if idx.size == 0:
        return None
    zf = lambda zz: np.interp(zz, z, f)  # noqa: E731  - interpolant keeps brentq cheap
    roots = [brentq(zf, z[i], z[i + 1]) for i in idx]
    return float(roots[0]), float(roots[-1])


def clad_resistance(p: CoreParams) -> float:
    """Thermal resistance of the cladding per unit length, Eq. (1.2.25), in m K/W."""
    d = p.d_rod_mm
    return float(np.log(d / (d - 2 * p.delta_clad_mm)) / (2 * np.pi * p.lam_clad))


def gap_resistance(p: CoreParams) -> float:
    """Thermal resistance of the helium gap per unit length (first term of Eq. 1.2.27)."""
    d_in = p.d_rod_mm - 2 * p.delta_clad_mm
    return float(np.log(d_in / p.d_pellet_mm) / (2 * np.pi * p.lam_gap))


def pellet_resistance(p: CoreParams) -> float:
    """Resistance of a pellet with central hole (second term of Eq. 1.2.27), in m K/W."""
    dt, dc = p.d_pellet_mm, p.d_hole_mm
    bracket = 0.5 - dc ** 2 / (dt ** 2 - dc ** 2) * np.log(dt / dc)
    return float(bracket / (2 * np.pi * p.lam_fuel))
