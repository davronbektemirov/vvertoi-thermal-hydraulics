import numpy as np

from vvertoi_th import REPORT
from vvertoi_th.cycle import cycle_points, efficiency_chain, report_points


def test_formulas_on_printed_table_do_not_give_printed_efficiency():
    """Eqs. 1.1.1-1.1.4 applied to the report's own Table 1.2 give 33.14 %, not 32.28 %."""
    e = efficiency_chain(report_points())
    np.testing.assert_allclose(e["eta0"], 37.342, atol=0.01)
    np.testing.assert_allclose(e["eta_gross"], 33.137, atol=0.01)
    assert abs(e["eta0"] - REPORT["eta0_pct"]) > 0.5


def test_iapws_points_match_table_except_entropy_of_f():
    ours, rep = cycle_points(), report_points()
    for name in ("g", "h", "b", "c", "d", "e", "k'"):
        np.testing.assert_allclose(ours[name].h, rep[name].h, rtol=2e-3)
    np.testing.assert_allclose(ours["d"].x, 0.84, atol=0.005)
    assert abs(ours["f"].s - rep["f"].s) > 0.1   # 6.892 vs printed 7.012 kJ/(kg K)
