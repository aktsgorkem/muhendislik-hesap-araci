"""Elektronik hesapları: direnç ağları, bölücüler, RC/RL, LED direnci, op-amp, renk kodu."""
import math

E12 = [1.0, 1.2, 1.5, 1.8, 2.2, 2.7, 3.3, 3.9, 4.7, 5.6, 6.8, 8.2]
E24 = [1.0, 1.1, 1.2, 1.3, 1.5, 1.6, 1.8, 2.0, 2.2, 2.4, 2.7, 3.0,
       3.3, 3.6, 3.9, 4.3, 4.7, 5.1, 5.6, 6.2, 6.8, 7.5, 8.2, 9.1]
RENKLER = ["siyah", "kahverengi", "kırmızı", "turuncu", "sarı", "yeşil", "mavi", "mor", "gri", "beyaz"]
TOLERANS = {"kahverengi": 1, "kırmızı": 2, "yeşil": 0.5, "mavi": 0.25, "mor": 0.1, "altın": 5, "gümüş": 10}


def seri(*R):
    return sum(R)


def paralel(*R):
    return 1 / sum(1 / r for r in R)


def gerilim_bolucu(Vin, R1, R2, yuk=None):
    """Vout = Vin·R2/(R1+R2). yuk verilirse R2'ye paralel bağlı yük direnci hesaba katılır."""
    R2e = paralel(R2, yuk) if yuk else R2
    return Vin * R2e / (R1 + R2e)


def bolucu_tasarla(Vin, Vout, R_toplam=10e3, seri_adi="E24"):
    """Vin'den Vout elde edecek en yakın standart R1, R2 çiftini arar."""
    dizi = E24 if seri_adi == "E24" else E12
    adaylar = [d * 10 ** u for u in range(1, 7) for d in dizi]
    en_iyi = None
    for R2 in adaylar:
        R1_ideal = R2 * (Vin / Vout - 1)
        if R1_ideal <= 0:
            continue
        R1 = min(adaylar, key=lambda r: abs(r - R1_ideal))
        cikis = gerilim_bolucu(Vin, R1, R2)
        puan = abs(cikis - Vout) + 1e-6 * abs((R1 + R2) - R_toplam) / R_toplam
        if en_iyi is None or puan < en_iyi[0]:
            en_iyi = (puan, R1, R2, cikis)
    _, R1, R2, cikis = en_iyi
    return {"R1": R1, "R2": R2, "Vout": cikis, "hata_%": 100 * (cikis - Vout) / Vout}


def standart_deger(R, seri_adi="E12", yukari=True):
    """Hesaplanan direnç için standart değer (yukari=True: bir üst değer, akımı sınırlar)."""
    dizi = (E24 if seri_adi == "E24" else E12) + [10.0]
    us = 10 ** math.floor(math.log10(R))
    if yukari:
        for d in dizi:
            if d * us >= R * (1 - 1e-9):
                return round(d * us, 6)
    return round(min((d * us for d in dizi), key=lambda v: abs(v - R)), 6)


def led_direnci(Vs, V_led, I, seri_adi="E12"):
    R = (Vs - V_led) / I
    Rs = standart_deger(R, seri_adi)
    I_gercek = (Vs - V_led) / Rs
    return {"R_hesap": R, "R_standart": Rs, "I_gercek_mA": I_gercek * 1000, "guc_mW": I_gercek ** 2 * Rs * 1000}


def rc(R, C):
    tau = R * C
    return {"tau": tau, "5tau": 5 * tau, "fc_Hz": 1 / (2 * math.pi * tau)}


def rc_sarj(Vs, R, C, t):
    return Vs * (1 - math.exp(-t / (R * C)))


def rc_desarj(V0, R, C, t):
    return V0 * math.exp(-t / (R * C))


def rl(R, L):
    tau = L / R
    return {"tau": tau, "5tau": 5 * tau, "fc_Hz": R / (2 * math.pi * L)}


def rlc_rezonans(L, C, R=None):
    f0 = 1 / (2 * math.pi * math.sqrt(L * C))
    sonuc = {"f0_Hz": f0, "w0": 2 * math.pi * f0}
    if R:
        sonuc["Q_seri"] = (1 / R) * math.sqrt(L / C)
    return sonuc


def opamp_eviren(Rf, Rin):
    return -Rf / Rin


def opamp_evirmeyen(Rf, Rg):
    return 1 + Rf / Rg


def renk_kodundan(*bantlar):
    """4 veya 5 bant: ('kahverengi','siyah','kırmızı','altın') -> 1000 Ω ±%5"""
    b = [x.lower() for x in bantlar]
    hane_sayisi = 2 if len(b) == 4 else 3
    deger = 0
    for renk in b[:hane_sayisi]:
        deger = deger * 10 + RENKLER.index(renk)
    carpan_renk = b[hane_sayisi]
    carpan = {"altın": 0.1, "gümüş": 0.01}.get(carpan_renk, None)
    if carpan is None:
        carpan = 10 ** RENKLER.index(carpan_renk)
    tolerans = TOLERANS.get(b[hane_sayisi + 1], None) if len(b) > hane_sayisi + 1 else 20
    return {"ohm": deger * carpan, "tolerans_%": tolerans}


def renk_koduna(R, tolerans="altın"):
    """4 bantlı renk kodu üretir. 4700 -> sarı mor kırmızı altın"""
    us = int(math.floor(math.log10(R))) - 1
    hane = round(R / 10 ** us)
    if hane >= 100:
        hane //= 10; us += 1
    carpan = {-1: "altın", -2: "gümüş"}.get(us, RENKLER[us] if 0 <= us <= 9 else None)
    return [RENKLER[hane // 10], RENKLER[hane % 10], carpan, tolerans]


def okunakli(R):
    for b, ek in ((1e6, "MΩ"), (1e3, "kΩ")):
        if R >= b:
            return f"{R / b:g} {ek}"
    return f"{R:g} Ω"
