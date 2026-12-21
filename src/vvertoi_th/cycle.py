"""Rankine cycle with steam separation and reheat, efficiency of the power unit (report 1.1).

Units in this module: temperature K or deg C (stated), pressure MPa, enthalpy kJ/kg,
entropy kJ/(kg K).  The report prints enthalpies in MJ/kg; we convert only when displaying.
"""
from __future__ import annotations

from dataclasses import dataclass

from iapws import IAPWS97

from .params import CycleParams

K0 = 273.15


@dataclass(frozen=True)
class Point:
    """Thermodynamic state point."""

    name: str
    t_c: float
    p_mpa: float
    h: float   # kJ/kg
    s: float   # kJ/(kg K)
    x: float   # steam quality, 0..1 (0 for sub-cooled liquid)


def _pt(name: str, w: IAPWS97) -> Point:
    x = w.x if w.x is not None and 0.0 <= w.x <= 1.0 else 0.0
    return Point(name, w.T - K0, w.P, w.h, w.s, x)


def cycle_points(cp: CycleParams = CycleParams()) -> dict[str, Point]:
    """State points a, g, h, b, c, d, e, f, k, k' computed from IAPWS-IF97."""
    pts: dict[str, Point] = {}
    kp = IAPWS97(P=cp.p_cond_mpa, x=0)                       # k': saturated condensate
    pts["k'"] = _pt("k'", kp)
    pts["a"] = _pt("a", IAPWS97(P=cp.p_live_mpa, s=kp.s))    # after feed pump (isentropic)
    pts["h"] = _pt("h", IAPWS97(P=cp.p_live_mpa, T=cp.t_feed_c + K0))
    pts["b"] = _pt("b", IAPWS97(P=cp.p_live_mpa, x=0))
    c = IAPWS97(P=cp.p_live_mpa, x=1)
    pts["c"] = _pt("c", c)
    d = IAPWS97(P=cp.p_sep_mpa, s=c.s)                       # isentropic expansion in HPC
    pts["d"] = Point("d", d.T - K0, d.P, d.h, d.s, d.x)
    pts["g"] = _pt("g", IAPWS97(P=cp.p_sep_mpa, x=0))        # separated water
    pts["e"] = _pt("e", IAPWS97(P=cp.p_sep_mpa, x=1))        # dry saturated steam
    f = IAPWS97(P=cp.p_sep_mpa, T=cp.t_reheat_c + K0)        # after 2nd reheater
    pts["f"] = _pt("f", f)
    k = IAPWS97(P=cp.p_cond_mpa, s=f.s)                      # isentropic expansion in LPC
    pts["k"] = Point("k", k.T - K0, k.P, k.h, k.s, k.x)
    return pts


def eta_no_regeneration(p: dict[str, Point], t_k_kelvin: float) -> float:
    """Cycle efficiency without regenerative extractions, Eq. (1.1.1), in per cent."""
    num = t_k_kelvin * (p["f"].s - p["k'"].s)
    den = ((p["c"].h - p["g"].h) * (p["e"].s - p["g"].s) / (p["c"].s - p["g"].s)
           + (p["g"].h - p["k'"].h) + (p["f"].h - p["e"].h))
    return (1.0 - num / den) * 100.0


def eta_infinite_regeneration(p: dict[str, Point], t_k_kelvin: float) -> float:
    """Cycle efficiency with infinitely many extractions, Eq. (1.1.2), in per cent."""
    num = t_k_kelvin * (p["f"].s - p["g"].s) * (p["c"].s - p["h"].s)
    den = ((p["c"].h - p["h"].h) * (p["e"].s - p["g"].s)
           + (p["f"].h - p["e"].h) * (p["c"].s - p["h"].s))
    return (1.0 - num / den) * 100.0


def eta_regenerative(eta0: float, eta_inf: float, n: int) -> float:
    """Efficiency with n real extractions, Eq. (1.1.3)."""
    return eta0 + (eta_inf - eta0) * n / (n + 1)


def eta_gross(eta_n: float, cp: CycleParams = CycleParams()) -> float:
    """Gross efficiency of the unit, Eq. (1.1.4), in per cent."""
    return eta_n * cp.eta_mech * cp.eta_gen * cp.eta_oi * cp.eta_heat_use


def efficiency_chain(p: dict[str, Point], cp: CycleParams = CycleParams()) -> dict[str, float]:
    """Run Eqs. 1.1.1-1.1.4 for a given set of state points."""
    t_k = p["k"].t_c + K0
    e0 = eta_no_regeneration(p, t_k)
    ei = eta_infinite_regeneration(p, t_k)
    en = eta_regenerative(e0, ei, cp.n_extractions)
    return {"eta0": e0, "eta_inf": ei, "eta_n": en, "eta_gross": eta_gross(en, cp)}


def report_points() -> dict[str, Point]:
    """The state points exactly as printed in the report's Table 1.2 (h in MJ/kg -> kJ/kg)."""
    rows = {
        "a": (34.62, 6.9, 0.15129, 0.49772, 0.0),
        "g": (190.18, 1.26, 0.8084, 2.2375, 0.0),
        "h": (225.3, 6.9, 0.96928, 2.5585, 0.0),
        "b": (284.86, 6.9, 1.2623, 3.113, 0.0),
        "c": (284.86, 6.9, 2.7739, 5.8219, 1.0),
        "d": (190.18, 1.26, 2.4691, 5.8219, 0.84),
        "e": (190.18, 1.26, 2.7854, 6.5046, 1.0),
        "f": (270.4, 1.26, 2.9795, 7.012, 1.0),
        "k": (34.451, 0.00546, 2.1087, 7.012, 0.84),
        "k'": (34.451, 0.00546, 0.14435, 0.49772, 0.0),
    }
    return {n: Point(n, t, p, h * 1000.0, s, x) for n, (t, p, h, s, x) in rows.items()}
