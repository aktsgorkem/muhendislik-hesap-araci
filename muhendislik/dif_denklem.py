"""Diferansiyel denklemler: analitik çözümler ve sayısal yöntemler (Euler, RK4)."""
import cmath
import math
from dataclasses import dataclass
from .ifade import derle


# ---------------------------------------------------------------- sayısal çözücüler
def euler(f, t0, y0, t_son, h):
    t, y = t0, y0
    ts, ys = [t], [y]
    while t < t_son - 1e-12:
        y = y + h * f(t, y)
        t = t + h
        ts.append(t); ys.append(y)
    return ts, ys


def rk4(f, t0, y0, t_son, h):
    """4. mertebe Runge-Kutta. y skaler veya liste (sistem) olabilir."""
    sistem = isinstance(y0, (list, tuple))

    def topla(a, b, k=1.0):
        return [ai + k * bi for ai, bi in zip(a, b)] if sistem else a + k * b

    t, y = t0, (list(y0) if sistem else y0)
    ts, ys = [t], [y]
    while t < t_son - 1e-12:
        k1 = f(t, y)
        k2 = f(t + h / 2, topla(y, k1, h / 2))
        k3 = f(t + h / 2, topla(y, k2, h / 2))
        k4 = f(t + h, topla(y, k3, h))
        if sistem:
            y = [yi + h / 6 * (a + 2 * b + 2 * c + d) for yi, a, b, c, d in zip(y, k1, k2, k3, k4)]
        else:
            y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        t += h
        ts.append(t); ys.append(y)
    return ts, ys


def ifadeden_coz(ifade: str, t0: float, y0: float, t_son: float, h: float = 0.01, yontem="rk4"):
    """dy/dt = ifade(t, y). Örn: '-2*y + sin(t)'"""
    g = derle(ifade, ("t", "y"))
    f = lambda t, y: g(t=t, y=y)
    return (rk4 if yontem == "rk4" else euler)(f, t0, y0, t_son, h)


# ---------------------------------------------------------------- 1. mertebe lineer, sabit katsayı
def birinci_mertebe(a: float, b: float, y0: float):
    """y' + a·y = b, y(0) = y0  ->  y(t) = b/a + (y0 − b/a)·e^(−a t)   (a ≠ 0)"""
    if a == 0:
        return (lambda t: y0 + b * t), f"y(t) = {y0:g} + {b:g}·t"
    ys = b / a
    return (lambda t: ys + (y0 - ys) * math.exp(-a * t)), f"y(t) = {ys:g} + ({y0 - ys:g})·e^(-{a:g}t)"


# ---------------------------------------------------------------- 2. mertebe homojen, sabit katsayı
@dataclass
class IkinciMertebeSonuc:
    kokler: tuple
    tur: str
    formul: str
    fonksiyon: object
    zeta: float = None
    wn: float = None


def ikinci_mertebe(a: float, b: float, c: float, y0: float, v0: float) -> IkinciMertebeSonuc:
    """a·y'' + b·y' + c·y = 0, y(0)=y0, y'(0)=v0. Karakteristik denklem a·r² + b·r + c = 0."""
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
        return IkinciMertebeSonuc((r1, r2), "Aşırı sönümlü (iki farklı reel kök)",
                                  f"y = {C1:.4g}·e^({r1:.4g}t) + {C2:.4g}·e^({r2:.4g}t)", f, zeta, wn)
    if abs(D) <= 1e-12:
        r = (-b / (2 * a))
        C1, C2 = y0, v0 - r * y0
        f = lambda t: (C1 + C2 * t) * math.exp(r * t)
        return IkinciMertebeSonuc((r, r), "Kritik sönümlü (çakışık kök)",
                                  f"y = ({C1:.4g} + {C2:.4g}·t)·e^({r:.4g}t)", f, zeta, wn)
    al, be = r1.real, abs(r1.imag)
    C1 = y0
    C2 = (v0 - al * y0) / be
    f = lambda t: math.exp(al * t) * (C1 * math.cos(be * t) + C2 * math.sin(be * t))
    tur = "Sönümsüz salınım (sanal kökler)" if abs(al) < 1e-12 else "Az sönümlü salınım (karmaşık kökler)"
    return IkinciMertebeSonuc((r1, r2), tur,
                              f"y = e^({al:.4g}t)·({C1:.4g}·cos({be:.4g}t) + {C2:.4g}·sin({be:.4g}t))", f, zeta, wn)


def ikinci_mertebe_sayisal(a, b, c, y0, v0, t_son, h=0.001, kuvvet="0"):
    """a·y'' + b·y' + c·y = F(t) sistemi: y1 = y, y2 = y'.  kuvvet: F(t) ifadesi."""
    F = derle(kuvvet, ("t",))
    f = lambda t, y: [y[1], (F(t=t) - b * y[1] - c * y[0]) / a]
    return rk4(f, 0.0, [y0, v0], t_son, h)
