"""Kiriş analizi: mesnet tepkileri, kesme kuvveti, eğilme momenti, gerilme ve sehim.

İşaret kuralı:
  * x soldan sağa, yükler aşağı doğru pozitif girilir (P = 10 kN aşağı -> 10000).
  * Kesme kuvveti V: kesitin solundaki yukarı kuvvetlerin toplamı.
  * Eğilme momenti M: pozitif = kiriş aşağı sarkar (alt lif çekmede).
  * Moment yükü M0: saat yönünün tersi pozitif.

Desteklenen mesnetler: "basit" (iki ucu basit mesnet, a ve b konumunda) ve "konsol" (x=0 ankastre).
"""
from dataclasses import dataclass, field
from math import pi
from typing import List, Tuple


@dataclass
class TekilYuk:
    x: float
    P: float          # N, aşağı pozitif


@dataclass
class YayiliYuk:
    x1: float
    x2: float
    q: float          # N/m, aşağı pozitif (düzgün yayılı)


@dataclass
class MomentYuku:
    x: float
    M0: float         # N·m, saat yönünün tersi pozitif


@dataclass
class Kiris:
    L: float
    mesnet: str = "basit"            # "basit" veya "konsol"
    a: float = 0.0                   # Sol mesnet konumu (basit)
    b: float = None                  # Sağ mesnet konumu (basit), None = L
    tekil: List[TekilYuk] = field(default_factory=list)
    yayili: List[YayiliYuk] = field(default_factory=list)
    moment: List[MomentYuku] = field(default_factory=list)

    def __post_init__(self):
        if self.b is None:
            self.b = self.L

    # ------------------------------------------------------------ yük toplamları
    def _toplam_kuvvet_ve_moment(self, nokta: float) -> Tuple[float, float]:
        """Bütün yüklerin toplamı (aşağı +) ve 'nokta'ya göre momentleri (saat yönü +)."""
        F = M = 0.0
        for y in self.tekil:
            F += y.P
            M += y.P * (y.x - nokta)
        for y in self.yayili:
            W = y.q * (y.x2 - y.x1)
            xc = (y.x1 + y.x2) / 2
            F += W
            M += W * (xc - nokta)
        for y in self.moment:
            M -= y.M0                  # saat tersi moment yükü, saat yönü toplamından çıkar
        return F, M

    def tepkiler(self):
        """Basit: (R_a, R_b) yukarı pozitif. Konsol: (R, M_ankastre) (M saat tersi pozitif)."""
        F, Ma = self._toplam_kuvvet_ve_moment(self.a if self.mesnet == "basit" else 0.0)
        if self.mesnet == "konsol":
            return F, Ma               # ΣFy: R = F ;  ΣM(0): M_A = Σ (yük·kol)
        Rb = Ma / (self.b - self.a)    # ΣM_a = 0
        Ra = F - Rb                    # ΣFy = 0
        return Ra, Rb

    # ------------------------------------------------------------ iç kuvvetler
    def kesme_moment(self, x: float) -> Tuple[float, float]:
        """x kesitinde V ve M (kesitin solundaki kuvvetlerden)."""
        V = M = 0.0
        if self.mesnet == "basit":
            Ra, Rb = self.tepkiler()
            for xr, R in ((self.a, Ra), (self.b, Rb)):
                if xr <= x:
                    V += R
                    M += R * (x - xr)
        else:
            R, MA = self.tepkiler()
            V += R
            M += R * x - MA
        for y in self.tekil:
            if y.x <= x:
                V -= y.P
                M -= y.P * (x - y.x)
        for y in self.yayili:
            if x > y.x1:
                uc = min(x, y.x2)
                W = y.q * (uc - y.x1)
                V -= W
                M -= W * (x - (y.x1 + uc) / 2)
        for y in self.moment:
            if y.x <= x:
                M -= y.M0
        return V, M

    def diyagram(self, n: int = 801):
        xs = [self.L * i / (n - 1) for i in range(n)]
        V, M = zip(*(self.kesme_moment(x) for x in xs))
        return xs, list(V), list(M)

    def maks_moment(self, n: int = 2001):
        xs, _, M = self.diyagram(n)
        i = max(range(len(M)), key=lambda k: abs(M[k]))
        return xs[i], M[i]

    # ------------------------------------------------------------ sehim
    def sehim(self, E: float, I: float, n: int = 2001):
        """EI·y'' = M(x) sayısal çift integrali. Aşağı sehim negatif döner.
        Basit: y(a)=y(b)=0. Konsol: y(0)=0, y'(0)=0."""
        xs, _, M = self.diyagram(n)
        h = xs[1] - xs[0]
        # Trapez kuralı ile iki kez integral (sabitler sonra eklenir)
        teta = [0.0]
        for i in range(1, n):
            teta.append(teta[-1] + (M[i - 1] + M[i]) / 2 * h / (E * I))
        y = [0.0]
        for i in range(1, n):
            y.append(y[-1] + (teta[i - 1] + teta[i]) / 2 * h)
        if self.mesnet == "konsol":
            return xs, y                     # Başlangıç koşulları zaten sıfır
        # y = y0(x) + C1·x + C2 ; y(a)=0, y(b)=0
        def ara(x):
            k = min(int(round(x / h)), n - 1)
            return y[k]
        ya, yb = ara(self.a), ara(self.b)
        C1 = -(yb - ya) / (self.b - self.a)
        C2 = -ya - C1 * self.a
        return xs, [yi + C1 * x + C2 for x, yi in zip(xs, y)]


# ---------------------------------------------------------------- kesitler
def dikdortgen(b: float, h: float):
    """Genişlik b, yükseklik h (m). Döner: (A, I, c)"""
    return b * h, b * h ** 3 / 12, h / 2


def daire(d: float):
    return pi * d ** 2 / 4, pi * d ** 4 / 64, d / 2


def boru(D: float, d: float):
    return pi * (D ** 2 - d ** 2) / 4, pi * (D ** 4 - d ** 4) / 64, D / 2


def I_profil(b: float, h: float, tf: float, tw: float):
    """Simetrik I profil: başlık genişliği b, toplam yükseklik h, başlık kalınlığı tf, gövde kalınlığı tw."""
    A = 2 * b * tf + (h - 2 * tf) * tw
    I = b * h ** 3 / 12 - (b - tw) * (h - 2 * tf) ** 3 / 12
    return A, I, h / 2


def egilme_gerilmesi(M: float, I: float, c: float) -> float:
    """σ = M·c / I  (Pa)"""
    return M * c / I


def diyagram_ciz(kiris: Kiris, E=None, I=None, dosya=None):
    import matplotlib.pyplot as plt
    xs, V, M = kiris.diyagram()
    satir = 3 if E and I else 2
    fig, ax = plt.subplots(satir, 1, sharex=True, figsize=(9, 2.6 * satir))
    ax[0].fill_between(xs, [v / 1000 for v in V], step="mid", alpha=0.4); ax[0].plot(xs, [v / 1000 for v in V])
    ax[0].set_ylabel("V (kN)"); ax[0].set_title("Kesme kuvveti diyagramı")
    ax[1].fill_between(xs, [m / 1000 for m in M], alpha=0.4, color="tab:orange"); ax[1].plot(xs, [m / 1000 for m in M], color="tab:orange")
    ax[1].set_ylabel("M (kN·m)"); ax[1].set_title("Eğilme momenti diyagramı")
    if satir == 3:
        _, y = kiris.sehim(E, I)
        ax[2].plot(xs, [v * 1000 for v in y], color="tab:green"); ax[2].set_ylabel("y (mm)"); ax[2].set_title("Elastik eğri (sehim)")
    for a in ax:
        a.axhline(0, color="k", lw=0.8); a.grid(True, alpha=0.4)
    ax[-1].set_xlabel("x (m)")
    fig.tight_layout()
    if dosya:
        fig.savefig(dosya, dpi=110)
    else:
        plt.show()
    plt.close(fig)
