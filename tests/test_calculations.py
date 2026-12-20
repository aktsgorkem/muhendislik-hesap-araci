"""Tests that compare against textbook formulas:  python -m pytest -v"""
import math
import pytest

from engcalc import beam as B, ode as DE, stats as ST, circuit as C
from engcalc.expr import compile_expr

E, I = 200e9, 8e-6          # Steel, example section


# ---------------------------------------------------------------- BEAM
def test_simple_beam_point_load():
    L, P, a = 4.0, 10000, 1.5
    b = B.Beam(L, point=[B.PointLoad(a, P)])
    Ra, Rb = b.reactions()
    assert Ra == pytest.approx(P * (L - a) / L) and Rb == pytest.approx(P * a / L)
    x, M = b.max_moment()
    assert x == pytest.approx(a, abs=0.01) and M == pytest.approx(P * a * (L - a) / L, rel=1e-3)


def test_simple_beam_distributed_load_and_deflection():
    L, q = 6.0, 5000
    b = B.Beam(L, distributed=[B.DistributedLoad(0, L, q)])
    assert b.reactions()[0] == pytest.approx(q * L / 2)
    assert b.max_moment()[1] == pytest.approx(q * L ** 2 / 8, rel=1e-4)
    xs, y = b.deflection(E, I)
    assert min(y) == pytest.approx(-5 * q * L ** 4 / (384 * E * I), rel=2e-3)   # 5qL⁴/384EI


def test_midspan_point_load_deflection():
    L, P = 3.0, 8000
    b = B.Beam(L, point=[B.PointLoad(L / 2, P)])
    _, y = b.deflection(E, I)
    assert min(y) == pytest.approx(-P * L ** 3 / (48 * E * I), rel=2e-3)        # PL³/48EI


def test_cantilever_end_load():
    L, P = 2.0, 3000
    b = B.Beam(L, support="cantilever", point=[B.PointLoad(L, P)])
    R, M = b.reactions()
    assert R == pytest.approx(P) and M == pytest.approx(P * L)
    assert b.shear_moment(0)[1] == pytest.approx(-P * L)                        # hogging at the fixed end
    _, y = b.deflection(E, I)
    assert y[-1] == pytest.approx(-P * L ** 3 / (3 * E * I), rel=2e-3)          # PL³/3EI


def test_cantilever_distributed():
    L, q = 2.0, 1000
    b = B.Beam(L, support="cantilever", distributed=[B.DistributedLoad(0, L, q)])
    _, y = b.deflection(E, I)
    assert y[-1] == pytest.approx(-q * L ** 4 / (8 * E * I), rel=2e-3)          # qL⁴/8EI


def test_moment_load_jump():
    L, M0 = 4.0, 2000
    b = B.Beam(L, moment=[B.MomentLoad(2.0, M0)])
    Ra, Rb = b.reactions()
    assert Ra == pytest.approx(M0 / L) and Rb == pytest.approx(-M0 / L)
    assert b.shear_moment(1.999)[1] == pytest.approx(M0 / 2, rel=1e-2)
    assert b.shear_moment(2.001)[1] == pytest.approx(-M0 / 2, rel=1e-2)


def test_overhanging_beam_equilibrium():
    """Supports at 0 and 4 m, beam 5 m long (1 m overhang), load at the tip: must be in equilibrium."""
    b = B.Beam(5.0, a=0, b=4, point=[B.PointLoad(5.0, 1000)])
    Ra, Rb = b.reactions()
    assert Ra + Rb == pytest.approx(1000) and Rb * 4 == pytest.approx(1000 * 5)
    assert b.shear_moment(4.0)[1] == pytest.approx(-1000, rel=1e-6)            # -P·1m at the support


def test_sections():
    A, I_, c = B.rectangle(0.1, 0.2)
    assert I_ == pytest.approx(0.1 * 0.2 ** 3 / 12) and c == 0.1
    A, I_, c = B.i_section(0.1, 0.2, 0.0085, 0.0056)       # approximately an IPE200
    assert 1.8e-5 < I_ < 2.0e-5


# ---------------------------------------------------------------- DIFFERENTIAL EQUATIONS
def test_first_order():
    f, _ = DE.first_order(2.0, 4.0, 0.0)                    # y' + 2y = 4, y(0)=0 -> 2(1-e^-2t)
    assert f(1.0) == pytest.approx(2 * (1 - math.exp(-2)))


def test_second_order_types():
    assert "Overdamped" in DE.second_order(1, 5, 4, 1, 0).kind
    assert "Critically" in DE.second_order(1, 4, 4, 1, 0).kind
    r = DE.second_order(1, 0.5, 4, 1, 0)
    assert "Underdamped" in r.kind and r.wn == pytest.approx(2) and r.zeta == pytest.approx(0.125)
    assert "Undamped" in DE.second_order(1, 0, 9, 1, 0).kind


@pytest.mark.parametrize("a,b,c", [(1, 5, 4), (1, 4, 4), (1, 0.5, 4), (2, 0, 8)])
def test_analytical_matches_numerical(a, b, c):
    r = DE.second_order(a, b, c, 1.0, 0.5)
    ts, ys = DE.second_order_numeric(a, b, c, 1.0, 0.5, 5.0, 0.001)
    for i in range(0, len(ts), 500):
        assert ys[i][0] == pytest.approx(r.function(ts[i]), abs=1e-6)


def test_rk4_vs_euler_accuracy():
    _, ye = DE.solve_expression("-y", 0, 1, 1, 0.1, "euler")
    _, yr = DE.solve_expression("-y", 0, 1, 1, 0.1, "rk4")
    exact = math.exp(-1)
    assert abs(yr[-1] - exact) < 1e-6 < abs(ye[-1] - exact)


def test_safe_expression():
    f = compile_expr("2*t^2 + sin(pi/2)*y", ("t", "y"))
    assert f(t=3, y=1) == pytest.approx(19)
    for bad in ("__import__('os')", "open('x')", "().__class__", "z + 1"):
        with pytest.raises((ValueError, SyntaxError)):
            compile_expr(bad)


# ---------------------------------------------------------------- STATISTICS
def test_describe():
    d = ST.describe([2, 4, 4, 4, 5, 5, 7, 9])
    assert d["mean"] == 5 and d["median"] == 4.5 and d["mode"] == [4.0]
    assert d["variance"] == pytest.approx(32 / 7)


def test_distributions():
    assert ST.binom_pmf(10, 0.1, 2) == pytest.approx(0.1937, abs=1e-4)
    assert ST.poisson_pmf(3, 5) == pytest.approx(0.1008, abs=1e-4)
    assert ST.normal_cdf(1.96) == pytest.approx(0.975, abs=1e-4)
    assert ST.normal_inv(0.975) == pytest.approx(1.96, abs=1e-3)
    assert ST.hypergeometric_pmf(20, 5, 4, 1) == pytest.approx(math.comb(5, 1) * math.comb(15, 3) / math.comb(20, 4))


def test_confidence_interval_t():
    r = ST.mean_confidence_interval([12.1, 11.8, 12.4, 12.0, 11.9, 12.2], 0.95)
    assert r["critical"] == pytest.approx(2.571) and r["lower"] == pytest.approx(11.840, abs=1e-3)


def test_t_table_interpolation_and_large_df():
    assert 2.000 < ST.t_critical(50) < 2.021
    assert ST.t_critical(500) == pytest.approx(1.96, abs=1e-3)


def test_z_test():
    r = ST.z_test(52, 50, 5, 36)                         # z = 2.4
    assert r["z"] == pytest.approx(2.4) and r["reject_H0"]


def test_regression():
    r = ST.linear_regression([1, 2, 3, 4], [3, 5, 7, 9])
    assert r["a"] == pytest.approx(1) and r["b"] == pytest.approx(2) and r["r"] == pytest.approx(1)


# ---------------------------------------------------------------- CIRCUITS
def test_resistor_networks():
    assert C.parallel(1e3, 1e3) == pytest.approx(500)
    assert C.voltage_divider(12, 10e3, 4.7e3) == pytest.approx(3.837, abs=1e-3)
    assert C.voltage_divider(10, 10e3, 10e3, load=10e3) == pytest.approx(10 / 3)


def test_design_divider():
    r = C.design_divider(12, 5)
    assert abs(r["error_%"]) < 2


def test_led_and_standard_values():
    r = C.led_resistor(5, 2, 0.015)
    assert r["R_standard"] == 220 and r["I_actual_mA"] < 15
    assert C.standard_value(4700) == 4700 and C.standard_value(5000) == 5600


def test_color_code():
    assert C.from_color_code("yellow", "violet", "red", "gold") == {"ohm": 4700, "tolerance_%": 5}
    assert C.to_color_code(4700) == ["yellow", "violet", "red", "gold"]
    assert C.to_color_code(10) == ["brown", "black", "black", "gold"]
    assert C.from_color_code(*C.to_color_code(220000))["ohm"] == pytest.approx(220000)


def test_rc_rlc():
    assert C.rc(10e3, 100e-9)["fc_Hz"] == pytest.approx(159.15, abs=0.01)
    assert C.rc_charge(5, 1e3, 1e-3, 1.0) == pytest.approx(5 * (1 - math.exp(-1)))
    assert C.rlc_resonance(10e-3, 1e-6)["f0_Hz"] == pytest.approx(1591.5, abs=0.1)
