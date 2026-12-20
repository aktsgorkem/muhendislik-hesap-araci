"""Differential equations: analytical solutions and numerical methods (Euler, RK4)."""
import cmath
import math
from dataclasses import dataclass
from .expr import compile_expr


# ---------------------------------------------------------------- numerical solvers
def euler(f, t0, y0, t_end, h):
    t, y = t0, y0
    ts, ys = [t], [y]
    while t < t_end - 1e-12:
        y = y + h * f(t, y)
        t = t + h
        ts.append(t); ys.append(y)
    return ts, ys


def rk4(f, t0, y0, t_end, h):
    """4th-order Runge-Kutta. y can be a scalar or a list (system)."""
    system = isinstance(y0, (list, tuple))

    def add(a, b, k=1.0):
        return [ai + k * bi for ai, bi in zip(a, b)] if system else a + k * b

    t, y = t0, (list(y0) if system else y0)
    ts, ys = [t], [y]
    while t < t_end - 1e-12:
        k1 = f(t, y)
        k2 = f(t + h / 2, add(y, k1, h / 2))
        k3 = f(t + h / 2, add(y, k2, h / 2))
        k4 = f(t + h, add(y, k3, h))
        if system:
            y = [yi + h / 6 * (a + 2 * b + 2 * c + d) for yi, a, b, c, d in zip(y, k1, k2, k3, k4)]
        else:
            y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        t += h
        ts.append(t); ys.append(y)
    return ts, ys


def solve_expression(text: str, t0: float, y0: float, t_end: float, h: float = 0.01, method="rk4"):
    """dy/dt = text(t, y). E.g. '-2*y + sin(t)'"""
    g = compile_expr(text, ("t", "y"))
    f = lambda t, y: g(t=t, y=y)
    return (rk4 if method == "rk4" else euler)(f, t0, y0, t_end, h)


# ---------------------------------------------------------------- 1st order linear, constant coefficients
def first_order(a: float, b: float, y0: float):
    """y' + a·y = b, y(0) = y0  ->  y(t) = b/a + (y0 − b/a)·e^(−a t)   (a ≠ 0)"""
    if a == 0:
        return (lambda t: y0 + b * t), f"y(t) = {y0:g} + {b:g}·t"
    ys = b / a
    return (lambda t: ys + (y0 - ys) * math.exp(-a * t)), f"y(t) = {ys:g} + ({y0 - ys:g})·e^(-{a:g}t)"


# ---------------------------------------------------------------- 2nd order homogeneous, constant coefficients
@dataclass
class SecondOrderResult:
    roots: tuple
    kind: str
    formula: str
    function: object
    zeta: float = None
    wn: float = None


def second_order(a: float, b: float, c: float, y0: float, v0: float) -> SecondOrderResult:
    """a·y'' + b·y' + c·y = 0, y(0)=y0, y'(0)=v0. Characteristic equation a·r² + b·r + c = 0."""
    D = b * b - 4 * a * c
    r1 = (-b + cmath.sqrt(D)) / (2 * a)
    r2 = (-b - cmath.sqrt(D)) / (2 * a)
    wn = math.sqrt(c / a) if c / a > 0 else None
    zeta = b / (2 * math.sqrt(a * c)) if a * c > 0 else None

    if D > 1e-12:
        r1, r2 = r1.real, r2.real
        # y = C1 e^(r1 t) + C2 e^(r2 t);  C1 + C2 = y0, r1 C1 + r2 C2 = v0
        C2 = (v0 - r1 * y0) / (r2 - r1)
        C1 = y0 - C2
        f = lambda t: C1 * math.exp(r1 * t) + C2 * math.exp(r2 * t)
        return SecondOrderResult((r1, r2), "Overdamped (two distinct real roots)",
                                 f"y = {C1:.4g}·e^({r1:.4g}t) + {C2:.4g}·e^({r2:.4g}t)", f, zeta, wn)
    if abs(D) <= 1e-12:
        r = (-b / (2 * a))
        C1, C2 = y0, v0 - r * y0
        f = lambda t: (C1 + C2 * t) * math.exp(r * t)
        return SecondOrderResult((r, r), "Critically damped (repeated root)",
                                 f"y = ({C1:.4g} + {C2:.4g}·t)·e^({r:.4g}t)", f, zeta, wn)
    al, be = r1.real, abs(r1.imag)
    C1 = y0
    C2 = (v0 - al * y0) / be
    f = lambda t: math.exp(al * t) * (C1 * math.cos(be * t) + C2 * math.sin(be * t))
    kind = "Undamped oscillation (imaginary roots)" if abs(al) < 1e-12 else "Underdamped oscillation (complex roots)"
    return SecondOrderResult((r1, r2), kind,
                             f"y = e^({al:.4g}t)·({C1:.4g}·cos({be:.4g}t) + {C2:.4g}·sin({be:.4g}t))", f, zeta, wn)


def second_order_numeric(a, b, c, y0, v0, t_end, h=0.001, force="0"):
    """a·y'' + b·y' + c·y = F(t) as a system: y1 = y, y2 = y'.  force: the F(t) expression."""
    F = compile_expr(force, ("t",))
    f = lambda t, y: [y[1], (F(t=t) - b * y[1] - c * y[0]) / a]
    return rk4(f, 0.0, [y0, v0], t_end, h)
