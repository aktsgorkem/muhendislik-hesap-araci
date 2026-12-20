"""Olasılık ve istatistik: tanımlayıcı istatistik, dağılımlar, güven aralığı, hipotez testi.

Sadece Python'un math modülü kullanılır (scipy gerekmez). t dağılımı için ders kitaplarındaki
tablo değerleri gömülüdür.
"""
import math
from collections import Counter

# ---------------------------------------------------------------- tanımlayıcı
def ozet(veri):
    x = sorted(float(v) for v in veri)
    n = len(x)
    if n < 2:
        raise ValueError("En az 2 veri gerekli")
    ort = sum(x) / n
    var = sum((v - ort) ** 2 for v in x) / (n - 1)
    med = (x[n // 2] if n % 2 else (x[n // 2 - 1] + x[n // 2]) / 2)
    sayim = Counter(x)
    en_cok = max(sayim.values())
    modlar = [k for k, s in sayim.items() if s == en_cok] if en_cok > 1 else []
    return {
        "n": n, "ortalama": ort, "medyan": med, "mod": modlar,
        "varyans": var, "std_sapma": math.sqrt(var),
        "min": x[0], "max": x[-1], "aciklik": x[-1] - x[0],
        "Q1": ceyrek(x, 0.25), "Q3": ceyrek(x, 0.75),
        "degisim_katsayisi_%": 100 * math.sqrt(var) / ort if ort else float("nan"),
    }


def ceyrek(sirali, p):
    """Doğrusal ara değerleme ile yüzdelik (Excel'deki ÇEYREKLİK.DHL ile aynı)."""
    k = (len(sirali) - 1) * p
    a, b = math.floor(k), math.ceil(k)
    return sirali[a] + (sirali[b] - sirali[a]) * (k - a)


# ---------------------------------------------------------------- kesikli dağılımlar
def binom_pmf(n, p, k):
    return math.comb(n, k) * p ** k * (1 - p) ** (n - k)


def binom_cdf(n, p, k):
    return sum(binom_pmf(n, p, i) for i in range(0, k + 1))


def poisson_pmf(lam, k):
    return math.exp(-lam) * lam ** k / math.factorial(k)


def poisson_cdf(lam, k):
    return sum(poisson_pmf(lam, i) for i in range(0, k + 1))


def geometrik_pmf(p, k):
    """İlk başarının k. denemede gelme olasılığı."""
    return (1 - p) ** (k - 1) * p


def hipergeometrik_pmf(N, K, n, k):
    """N parçalık partide K kusurlu var, n tane çekiliyor: tam k kusurlu gelme olasılığı."""
    return math.comb(K, k) * math.comb(N - K, n - k) / math.comb(N, n)


# ---------------------------------------------------------------- sürekli dağılımlar
def normal_cdf(x, mu=0.0, sigma=1.0):
    return 0.5 * (1 + math.erf((x - mu) / (sigma * math.sqrt(2))))


def normal_ters(p, mu=0.0, sigma=1.0):
    """Φ⁻¹(p): ikiye bölme ile (tablo okumanın tersi)."""
    if not 0 < p < 1:
        raise ValueError("p 0 ile 1 arasında olmalı")
    alt, ust = -10.0, 10.0
    for _ in range(100):
        orta = (alt + ust) / 2
        if normal_cdf(orta) < p:
            alt = orta
        else:
            ust = orta
    return mu + sigma * (alt + ust) / 2


def ustel_cdf(x, lam):
    return 1 - math.exp(-lam * x) if x > 0 else 0.0


# ---------------------------------------------------------------- t tablosu (iki yönlü kritik değerler)
_T_TABLO = {   # df: (%90, %95, %99)
    1: (6.314, 12.706, 63.657), 2: (2.920, 4.303, 9.925), 3: (2.353, 3.182, 5.841),
    4: (2.132, 2.776, 4.604), 5: (2.015, 2.571, 4.032), 6: (1.943, 2.447, 3.707),
    7: (1.895, 2.365, 3.499), 8: (1.860, 2.306, 3.355), 9: (1.833, 2.262, 3.250),
    10: (1.812, 2.228, 3.169), 11: (1.796, 2.201, 3.106), 12: (1.782, 2.179, 3.055),
    13: (1.771, 2.160, 3.012), 14: (1.761, 2.145, 2.977), 15: (1.753, 2.131, 2.947),
    16: (1.746, 2.120, 2.921), 17: (1.740, 2.110, 2.898), 18: (1.734, 2.101, 2.878),
    19: (1.729, 2.093, 2.861), 20: (1.725, 2.086, 2.845), 21: (1.721, 2.080, 2.831),
    22: (1.717, 2.074, 2.819), 23: (1.714, 2.069, 2.807), 24: (1.711, 2.064, 2.797),
    25: (1.708, 2.060, 2.787), 26: (1.706, 2.056, 2.779), 27: (1.703, 2.052, 2.771),
    28: (1.701, 2.048, 2.763), 29: (1.699, 2.045, 2.756), 30: (1.697, 2.042, 2.750),
    40: (1.684, 2.021, 2.704), 60: (1.671, 2.000, 2.660), 120: (1.658, 1.980, 2.617),
}
_GUVEN_INDEX = {0.90: 0, 0.95: 1, 0.99: 2}


def t_kritik(df, guven=0.95):
    if guven not in _GUVEN_INDEX:
        raise ValueError("Güven düzeyi 0.90, 0.95 veya 0.99 olmalı")
    i = _GUVEN_INDEX[guven]
    if df in _T_TABLO:
        return _T_TABLO[df][i]
    if df > 120:
        return normal_ters(1 - (1 - guven) / 2)
    alt = max(k for k in _T_TABLO if k < df)        # Tabloda olmayan df: doğrusal ara değer
    ust = min(k for k in _T_TABLO if k > df)
    a, b = _T_TABLO[alt][i], _T_TABLO[ust][i]
    return a + (b - a) * (df - alt) / (ust - alt)


# ---------------------------------------------------------------- tahmin ve test
def ortalama_guven_araligi(veri, guven=0.95, sigma=None):
    """sigma biliniyorsa z, bilinmiyorsa t dağılımı kullanılır."""
    o = ozet(veri)
    n = o["n"]
    if sigma is not None:
        kritik = normal_ters(1 - (1 - guven) / 2)
        hata = kritik * sigma / math.sqrt(n)
        yontem = "z"
    else:
        kritik = t_kritik(n - 1, guven)
        hata = kritik * o["std_sapma"] / math.sqrt(n)
        yontem = f"t (df={n - 1})"
    return {"alt": o["ortalama"] - hata, "ust": o["ortalama"] + hata, "hata_payi": hata,
            "kritik": kritik, "yontem": yontem, "ortalama": o["ortalama"]}


def oran_guven_araligi(basari, n, guven=0.95):
    p = basari / n
    z = normal_ters(1 - (1 - guven) / 2)
    hata = z * math.sqrt(p * (1 - p) / n)
    return {"p": p, "alt": p - hata, "ust": p + hata, "hata_payi": hata}


def z_testi(ornek_ort, mu0, sigma, n, alfa=0.05, yon="iki"):
    """H0: μ = μ0. yon: 'iki', 'buyuk' (H1: μ > μ0) veya 'kucuk' (H1: μ < μ0)."""
    z = (ornek_ort - mu0) / (sigma / math.sqrt(n))
    if yon == "iki":
        p = 2 * (1 - normal_cdf(abs(z)))
    elif yon == "buyuk":
        p = 1 - normal_cdf(z)
    else:
        p = normal_cdf(z)
    return {"z": z, "p_degeri": p, "H0_reddedilir": p < alfa,
            "yorum": ("H0 reddedilir: fark anlamlı" if p < alfa else "H0 reddedilemez: fark anlamlı değil")}


def dogrusal_regresyon(x, y):
    """En küçük kareler: y = a + b·x, r korelasyon katsayısı."""
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    b = sxy / sxx
    a = my - b * mx
    r = sxy / math.sqrt(sxx * syy)
    return {"a": a, "b": b, "r": r, "r2": r * r}
