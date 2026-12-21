"""All input data and reference ("report") results in one place.

Every number in ``CoreParams`` / ``CycleParams`` is copied from the course project
(Tables 1.1-1.3 and section 1.3-1.4). Values that the report does not state and that
had to be inferred are marked ``# INFERRED``.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class CycleParams:
    """Turbine-cycle inputs (report Table 1.1, K-1250-6.9/25)."""

    p_live_mpa: float = 6.9        # live-steam pressure
    p_sep_mpa: float = 1.26        # pressure in separator / reheaters (report Table 1.2)
    p_cond_mpa: float = 0.00546    # condenser pressure (Table 1.2)
    t_feed_c: float = 225.3        # feed-water temperature
    t_reheat_c: float = 270.4      # steam temperature after 2nd reheater
    n_extractions: int = 7         # number of regenerative extractions
    eta_mech: float = 0.97
    eta_gen: float = 0.98
    eta_oi: float = 0.85
    eta_heat_use: float = 0.98


@dataclass(frozen=True)
class CoreParams:
    """Core geometry, materials and operating point (report Table 1.3)."""

    w_el_mw: float = 1255.0
    eta_gross_used: float = 0.323  # value used in Eq. 1.2.1 (rounded from 32.28 %)
    h_core_m: float = 3.73
    n_fa: int = 163                # fuel assemblies
    n_rods: int = 313              # fuel rods per assembly
    n_gt: int = 18                 # guide tubes per assembly
    d_rod_mm: float = 9.1
    d_pellet_mm: float = 7.6
    delta_clad_mm: float = 0.57
    d_hole_mm: float = 1.2         # central hole in pellet
    d_gt_mm: float = 13.0
    pitch_mm: float = 12.75
    fa_size_mm: float = 235.1      # INFERRED: reproduces F_cell = 47 866.96 mm^2 (Eq. 1.2.8)
    k_r: float = 1.4
    k_z: float = 1.5
    t_in_c: float = 297.2
    t_out_c: float = 328.8
    h_in_j_kg: float = 1.3219e6
    h_out_j_kg: float = 1.5072e6
    p_primary_mpa: float = 16.2    # INFERRED from n = 0.105*p - 0.5 = 1.201 in Eq. 1.3.5
    lam_clad: float = 21.0
    lam_fuel: float = 3.2
    lam_gap: float = 0.35
    # water properties the report uses at the mean coolant temperature
    lam_w_report: float = 0.54
    mu_w_report: float = 8.366e-5
    pr_w_report: float = 0.90707
    boil_a: float = 9.0            # constant A in alpha_boil = A*q^(2/3)
    boil_m: float = 2.0 / 3.0
    # hydraulics
    rho_w_report: float = 4818.5   # mass flux rho*w, kg/(m^2 s)   (Eq. 1.3.5) INFERRED origin
    eta_pump: float = 0.85
    xi_in: float = 2.0
    xi_low_grid: float = 0.8
    xi_spacer: float = 0.4
    n_spacers: int = 13
    xi_up_grid: float = 0.8
    xi_out: float = 0.6


# Results printed in the course project, used ONLY as reference values to compare against.
REPORT: dict[str, float] = {
    "eta0_pct": 36.45736087,
    "eta_inf_pct": 41.38274786,
    "eta_n_pct": 40.76707449,
    "eta_gross_pct": 32.28139978,
    "q_th_mw": 3885.0,
    "q0_w_m": 4.29e4,
    "h_eff_m": 3.92,
    "cp_j_kgk": 5863.92,
    "g_kg_s": 20966.0,
    "t_amp_k": 17.8,
    "t_mid_c": 314.9,
    "t_out_hot_c": 332.65,
    "f_cell_mm2": 47866.96,
    "f_coolant_mm2": 25120.63,
    "d_h_mm": 10.38,
    "re": 6.353e5,
    "nu1": 932.98,
    "nu2": 970.88,
    "alpha_mean": 4.95e4,
    "t_wall_out_max_c": 350.1,
    "t_wall_out_boil_max_c": 349.05,
    "r_clad": 0.001,
    "r_gap_fuel": 0.034,
    "t_clad_in_max_c": 390.25,
    "t_fuel_max_c": 1846.82,
    "t_sat_c": 348.36,
    "z_boil_start_m": 0.26655,
    "z_boil_end_m": 1.060616,
    "k_dnb": 2.238,
    "dp_fric_pa": 88293.73,
    "dp_acc_pa": 3643.14,
    "dp_lvl_pa": 25453.4,
    "dp_loc_pa": 158145.9,
    "dp_total_pa": 275536.15,
    "n_pump_mw": 9.1938,
    "psi_pct": 0.73,
    "w_mean_m_s": 6.927,
}
