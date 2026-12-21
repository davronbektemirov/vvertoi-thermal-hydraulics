"""Automated checks; the same assertions are run inside lecture.ipynb (section 5-6)."""
import numpy as np
import pytest
from scipy.integrate import quad

from vvertoi_th import REPORT, CoreParams
from vvertoi_th import core
from vvertoi_th.pipeline import run_case, run_hydraulics

P = CoreParams()


def test_effective_height_satisfies_definition_of_kz():
    """K_z = H / integral(cos(pi z/H_eff)) over the core height (Eq. 1.2.4)."""
    h_eff = core.effective_height(P.h_core_m, P.k_z)
    integral, _ = quad(lambda z: np.cos(np.pi * z / h_eff), -P.h_core_m / 2, P.h_core_m / 2)
    np.testing.assert_allclose(P.h_core_m / integral, P.k_z, rtol=1e-9)
    np.testing.assert_allclose(h_eff, REPORT["h_eff_m"], rtol=0.005)


def test_hot_channel_energy_balance():
    """Hot-channel heat-up must equal K_r times the core-average heat-up (energy conservation)."""
    target = P.k_r * (P.t_out_c - P.t_in_c)
    good = run_case(P, "corrected").scalars["t_out_hot_c"] - P.t_in_c
    bad = run_case(P, "report").scalars["t_out_hot_c"] - P.t_in_c
    np.testing.assert_allclose(good, target, rtol=0.01)
    assert abs(bad - target) / target > 0.15       # the printed amplitude 17.8 K violates it


def test_single_phase_heat_transfer_matches_report():
    geo = core.flow_geometry(P)
    q = core.thermal_power_w(P)
    g = core.mass_flow(P, q)
    re = core.reynolds(g, P.n_fa, geo, P.mu_w_report)
    np.testing.assert_allclose(re, REPORT["re"], rtol=0.005)
    np.testing.assert_allclose(core.nusselt_petukhov(re, P.pr_w_report), REPORT["nu1"], rtol=0.005)
    np.testing.assert_allclose(core.nusselt_dittus_boelter(re, P.pr_w_report), REPORT["nu2"], rtol=0.005)
    np.testing.assert_allclose(geo.f_cool * 1e6, REPORT["f_coolant_mm2"], rtol=1e-4)


def test_report_mode_reproduces_cladding_temperatures():
    sc = run_case(P, "report").scalars
    np.testing.assert_allclose(sc["t_out_hot_c"], REPORT["t_out_hot_c"], atol=0.2)
    np.testing.assert_allclose(sc["t_wall_out_max_c"], REPORT["t_wall_out_max_c"], atol=0.5)
    np.testing.assert_allclose(sc["t_wall_out_boil_max_c"], REPORT["t_wall_out_boil_max_c"], atol=0.5)
    np.testing.assert_allclose(sc["t_clad_in_max_c"], REPORT["t_clad_in_max_c"], atol=1.0)
    np.testing.assert_allclose(sc["t_fuel_max_c"], REPORT["t_fuel_max_c"], atol=1.0)


def test_pellet_gap_resistance_does_not_match_printed_value():
    """Documented discrepancy: Eq. (1.2.27) gives 0.0436 m K/W, the report prints 0.034."""
    r = core.gap_resistance(P) + core.pellet_resistance(P)
    np.testing.assert_allclose(r, 0.0436, atol=5e-4)
    assert abs(r - REPORT["r_gap_fuel"]) / REPORT["r_gap_fuel"] > 0.2


def test_pressure_drop_reproduces_report():
    h = run_hydraulics(P)
    for key, ref in (("dp_fric_pa", "dp_fric_pa"), ("dp_acc_pa", "dp_acc_pa"),
                     ("dp_lvl_pa", "dp_lvl_pa"), ("dp_loc_pa", "dp_loc_pa"),
                     ("dp_total_pa", "dp_total_pa"), ("n_pump_mw", "n_pump_mw")):
        np.testing.assert_allclose(h[key], REPORT[ref], rtol=0.01)
    np.testing.assert_allclose(
        h["dp_total_pa"], h["dp_fric_pa"] + h["dp_acc_pa"] + h["dp_lvl_pa"] + h["dp_loc_pa"])


def test_mass_flux_inconsistency_in_report():
    """rho*w = G/(N F) is 5121 kg/m2 s, the report uses 4818.5 (6 % lower)."""
    h = run_hydraulics(P, self_consistent_flux=True)
    np.testing.assert_allclose(h["rho_w"], 5120.9, rtol=1e-3)
    assert h["n_pump_mw"] > 1.1 * REPORT["n_pump_mw"]


def test_grid_convergence_of_fuel_temperature():
    coarse = run_case(P, "corrected", n_z=401).scalars["t_fuel_max_c"]
    fine = run_case(P, "corrected", n_z=6001).scalars["t_fuel_max_c"]
    assert abs(coarse - fine) < 1.0
