"""Beam analysis: support reactions, shear force, bending moment, stress and deflection.

Sign convention:
  * x runs left to right, loads are entered positive downward (P = 10 kN down -> 10000).
  * Shear force V: sum of the upward forces to the left of the section.
  * Bending moment M: positive = the beam sags (bottom fibre in tension).
  * Moment load M0: counter-clockwise positive.

Supported types: "simple" (simply supported at positions a and b) and "cantilever" (fixed at x=0).
"""
from dataclasses import dataclass, field
from math import pi
from typing import List, Tuple


@dataclass
class PointLoad:
    x: float
    P: float          # N, downward positive


@dataclass
class DistributedLoad:
    x1: float
    x2: float
    q: float          # N/m, downward positive (uniform)


@dataclass
class MomentLoad:
    x: float
    M0: float         # N·m, counter-clockwise positive


@dataclass
class Beam:
    L: float
    support: str = "simple"          # "simple" or "cantilever"
    a: float = 0.0                   # Left support position (simple)
    b: float = None                  # Right support position (simple), None = L
    point: List[PointLoad] = field(default_factory=list)
    distributed: List[DistributedLoad] = field(default_factory=list)
    moment: List[MomentLoad] = field(default_factory=list)

    def __post_init__(self):
        if self.b is None:
            self.b = self.L

    # ------------------------------------------------------------ load totals
    def _total_force_and_moment(self, about: float) -> Tuple[float, float]:
        """Sum of all loads (down +) and their moments about 'about' (clockwise +)."""
        F = M = 0.0
        for ld in self.point:
            F += ld.P
            M += ld.P * (ld.x - about)
        for ld in self.distributed:
            W = ld.q * (ld.x2 - ld.x1)
            xc = (ld.x1 + ld.x2) / 2
            F += W
            M += W * (xc - about)
        for ld in self.moment:
            M -= ld.M0                 # counter-clockwise moment load, subtract from the clockwise sum
        return F, M

    def reactions(self):
        """Simple: (R_a, R_b) upward positive. Cantilever: (R, M_fixed) (M counter-clockwise positive)."""
        F, Ma = self._total_force_and_moment(self.a if self.support == "simple" else 0.0)
        if self.support == "cantilever":
            return F, Ma               # ΣFy: R = F ;  ΣM(0): M_A = Σ (load·arm)
        Rb = Ma / (self.b - self.a)    # ΣM_a = 0
        Ra = F - Rb                    # ΣFy = 0
        return Ra, Rb

    # ------------------------------------------------------------ internal forces
    def shear_moment(self, x: float) -> Tuple[float, float]:
        """V and M at section x (from the forces to the left of the section)."""
        V = M = 0.0
        if self.support == "simple":
            Ra, Rb = self.reactions()
            for xr, R in ((self.a, Ra), (self.b, Rb)):
                if xr <= x:
                    V += R
                    M += R * (x - xr)
        else:
            R, MA = self.reactions()
            V += R
            M += R * x - MA
        for ld in self.point:
            if ld.x <= x:
                V -= ld.P
                M -= ld.P * (x - ld.x)
        for ld in self.distributed:
            if x > ld.x1:
                end = min(x, ld.x2)
                W = ld.q * (end - ld.x1)
                V -= W
                M -= W * (x - (ld.x1 + end) / 2)
        for ld in self.moment:
            if ld.x <= x:
                M -= ld.M0
        return V, M

    def diagram(self, n: int = 801):
        xs = [self.L * i / (n - 1) for i in range(n)]
        V, M = zip(*(self.shear_moment(x) for x in xs))
        return xs, list(V), list(M)

    def max_moment(self, n: int = 2001):
        xs, _, M = self.diagram(n)
        i = max(range(len(M)), key=lambda k: abs(M[k]))
        return xs[i], M[i]

    # ------------------------------------------------------------ deflection
    def deflection(self, E: float, I: float, n: int = 2001):
        """Numerical double integral of EI·y'' = M(x). Downward deflection is negative.
        Simple: y(a)=y(b)=0. Cantilever: y(0)=0, y'(0)=0."""
        xs, _, M = self.diagram(n)
        h = xs[1] - xs[0]
        # Integrate twice with the trapezoidal rule (constants added afterwards)
        theta = [0.0]
        for i in range(1, n):
            theta.append(theta[-1] + (M[i - 1] + M[i]) / 2 * h / (E * I))
        y = [0.0]
        for i in range(1, n):
            y.append(y[-1] + (theta[i - 1] + theta[i]) / 2 * h)
        if self.support == "cantilever":
            return xs, y                     # Initial conditions are already zero
        # y = y0(x) + C1·x + C2 ; y(a)=0, y(b)=0
        def at(x):
            k = min(int(round(x / h)), n - 1)
            return y[k]
        ya, yb = at(self.a), at(self.b)
        C1 = -(yb - ya) / (self.b - self.a)
        C2 = -ya - C1 * self.a
        return xs, [yi + C1 * x + C2 for x, yi in zip(xs, y)]


# ---------------------------------------------------------------- cross-sections
def rectangle(b: float, h: float):
    """Width b, height h (m). Returns: (A, I, c)"""
    return b * h, b * h ** 3 / 12, h / 2


def circle(d: float):
    return pi * d ** 2 / 4, pi * d ** 4 / 64, d / 2


def tube(D: float, d: float):
    return pi * (D ** 2 - d ** 2) / 4, pi * (D ** 4 - d ** 4) / 64, D / 2


def i_section(b: float, h: float, tf: float, tw: float):
    """Symmetric I-section: flange width b, total height h, flange thickness tf, web thickness tw."""
    A = 2 * b * tf + (h - 2 * tf) * tw
    I = b * h ** 3 / 12 - (b - tw) * (h - 2 * tf) ** 3 / 12
    return A, I, h / 2


def bending_stress(M: float, I: float, c: float) -> float:
    """σ = M·c / I  (Pa)"""
    return M * c / I


def plot_diagrams(beam: Beam, E=None, I=None, path=None):
    import matplotlib.pyplot as plt
    xs, V, M = beam.diagram()
    rows = 3 if E and I else 2
    fig, ax = plt.subplots(rows, 1, sharex=True, figsize=(9, 2.6 * rows))
    ax[0].fill_between(xs, [v / 1000 for v in V], step="mid", alpha=0.4); ax[0].plot(xs, [v / 1000 for v in V])
    ax[0].set_ylabel("V (kN)"); ax[0].set_title("Shear force diagram")
    ax[1].fill_between(xs, [m / 1000 for m in M], alpha=0.4, color="tab:orange"); ax[1].plot(xs, [m / 1000 for m in M], color="tab:orange")
    ax[1].set_ylabel("M (kN·m)"); ax[1].set_title("Bending moment diagram")
    if rows == 3:
        _, y = beam.deflection(E, I)
        ax[2].plot(xs, [v * 1000 for v in y], color="tab:green"); ax[2].set_ylabel("y (mm)"); ax[2].set_title("Elastic curve (deflection)")
    for a in ax:
        a.axhline(0, color="k", lw=0.8); a.grid(True, alpha=0.4)
    ax[-1].set_xlabel("x (m)")
    fig.tight_layout()
    if path:
        fig.savefig(path, dpi=110)
    else:
        plt.show()
    plt.close(fig)
