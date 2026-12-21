"""End-to-end hot-channel calculation, used by the notebook summary and by the tests."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

import numpy as np

from . import core, dnb, hydraulics
from .params import CoreParams

AmpMode = Literal["report", "corrected"]
R_GAP_FUEL_REPORT = 0.034   # m K/W, value printed after Eq. (1.2.27); cannot be derived from its inputs


@dataclass
class Case:
    """Results of one run of the hot-channel model."""

    mode: str
    z: np.ndarray
    t_liq: np.ndarray
    t_wall_1ph: np.ndarray
    t_wall: np.ndarray
    t_clad_in: np.ndarray
    t_fuel: np.ndarray
    x: np.ndarray
    q_f: np.ndarray
    scalars: dict[str, float] = field(default_factory=dict)


def run_case(p: CoreParams = CoreParams(), mode: AmpMode = "corrected", n_z: int = 1501,
             rho_w: float | None = None) -> Case:
    """Run the thermal model of section 1.2-1.3.

    mode="report"    : coolant heat-up amplitude and gap+fuel resistance as printed in the report
    mode="corrected" : amplitude N N q0 H_eff/(pi G cp) and resistances from Eq. (1.2.27)
    """
    q_th = core.thermal_power_w(p)
    q0 = core.peak_linear_power(p, q_th)
    h_eff = core.effective_height(p.h_core_m, p.k_z)
    cp, g = core.mean_cp(p), core.mass_flow(p, q_th)
    geo = core.flow_geometry(p)
    sat = core.saturation(p.p_primary_mpa)
    z = np.linspace(-p.h_core_m / 2, p.h_core_m / 2, n_z)

    amp_report = p.n_fa * p.n_rods * q0 / (g * cp)
    t_liq = core.coolant_temperature(z, p, q0, g, cp, h_eff,
                                     amp_k=amp_report if mode == "report" else None)
    re = core.reynolds(g, p.n_fa, geo, p.mu_w_report)
    alpha = core.alpha_single_phase(re, p.pr_w_report, p.lam_w_report, geo.d_h)["mean"]
    q_f = core.heat_flux(z, q0, h_eff, p.d_rod_mm * 1e-3)
    w = core.wall_temperature(z, t_liq, q_f, alpha, sat["t_sat"], p.boil_a, p.boil_m)
    q_l = q0 * np.cos(np.pi * z / h_eff)
    t_clad_in = w["t_1ph"] + core.clad_resistance(p) * q_l          # as in the report: 1-phase wall
    r_gf = (R_GAP_FUEL_REPORT if mode == "report"
            else core.gap_resistance(p) + core.pellet_resistance(p))
    t_fuel = t_clad_in + r_gf * q_l

    x = dnb.steam_quality(z, p.h_in_j_kg, p.n_fa, p.n_rods, g, h_eff, p.h_core_m, q0,
                          sat["h_liq"], sat["r"])
    rho_w = p.rho_w_report if rho_w is None else rho_w
    k_dnb, i_k = dnb.dnb_margin(dnb.critical_flux_bezrukov(x, p.p_primary_mpa, rho_w), q_f)

    sc = {
        "q_th_mw": q_th / 1e6, "q0_w_m": q0, "h_eff_m": h_eff, "cp_j_kgk": cp, "g_kg_s": g,
        "re": re, "alpha_mean": alpha, "t_sat_c": sat["t_sat"], "amp_k": float(
            (t_liq[-1] - p.t_in_c) / (1 + np.sin(np.pi * p.h_core_m / (2 * h_eff)))),
        "t_out_hot_c": float(t_liq[-1]),
        "t_wall_out_max_c": float(w["t_1ph"].max()),
        "z_wall_out_max_m": float(z[w["t_1ph"].argmax()]),
        "t_wall_out_boil_max_c": float(w["t_wall"].max()),
        "t_clad_in_max_c": float(t_clad_in.max()), "z_clad_in_max_m": float(z[t_clad_in.argmax()]),
        "t_fuel_max_c": float(t_fuel.max()), "z_fuel_max_m": float(z[t_fuel.argmax()]),
        "r_gap_fuel": r_gf, "k_dnb": k_dnb, "z_dnb_m": float(z[i_k]),
        "x_max": float(x.max()),
    }
    iv = core.boiling_interval(z, w["t_1ph"], sat["t_sat"])
    sc["z_boil_start_m"], sc["z_boil_end_m"] = iv if iv else (np.nan, np.nan)
    return Case(mode, z, t_liq, w["t_1ph"], w["t_wall"], t_clad_in, t_fuel, x, q_f, sc)


def run_hydraulics(p: CoreParams = CoreParams(), self_consistent_flux: bool = False
                   ) -> dict[str, float]:
    """Pressure drop and pumping power, Eqs. (1.4.1)-(1.4.10)."""
    q_th = core.thermal_power_w(p)
    g = core.mass_flow(p, q_th)
    geo = core.flow_geometry(p)
    re = core.reynolds(g, p.n_fa, geo, p.mu_w_report)
    rho_in = core.coolant_props(p.t_in_c, p.p_primary_mpa)["rho"]
    rho_out = core.coolant_props(p.t_out_c, p.p_primary_mpa)["rho"]
    rho_m = 0.5 * (rho_in + rho_out)
    rho_w = g / (p.n_fa * geo.f_cool) if self_consistent_flux else p.rho_w_report
    w = rho_w / rho_m
    xi = hydraulics.friction_factor_bundle(re, p.pitch_mm, p.d_rod_mm)
    dp = hydraulics.pressure_drop(p, xi, geo.d_h, rho_m, rho_in, rho_out, w, rho_w)
    v_fa = w * geo.f_cool
    n_w = hydraulics.pumping_power_w(dp["total"], v_fa, p.n_fa, p.eta_pump)
    return {"rho_in": rho_in, "rho_out": rho_out, "rho_mean": rho_m, "rho_w": rho_w, "w": w,
            "xi_tr": xi, "dp_fric_pa": dp["fric"], "dp_acc_pa": dp["acc"],
            "dp_lvl_pa": dp["lvl"], "dp_loc_pa": dp["loc"], "dp_total_pa": dp["total"],
            "v_fa": v_fa, "n_pump_mw": n_w / 1e6, "psi_pct": n_w / (p.w_el_mw * 1e6) * 100}
