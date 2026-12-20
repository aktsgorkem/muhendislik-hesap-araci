"""Menülü mühendislik hesap aracı.  Çalıştır:  python -m muhendislik"""
import math
import sys

from . import kiris as K
from . import dif_denklem as DD
from . import istatistik as ST
from . import devre as DV


def sayi(soru, varsayilan=None):
    while True:
        ek = f" [{varsayilan}]" if varsayilan is not None else ""
        cevap = input(f"{soru}{ek}: ").strip().replace(",", ".")
        if cevap == "" and varsayilan is not None:
            return float(varsayilan)
        try:
            return float(cevap)
        except ValueError:
            print("  Sayı gir (ondalık için nokta veya virgül).")


def secim(baslik, secenekler):
    print(f"\n== {baslik} ==")
    for i, s in enumerate(secenekler, 1):
        print(f"  {i}) {s}")
    print("  0) Geri")
    while True:
        c = input("Seçim: ").strip()
        if c.isdigit() and 0 <= int(c) <= len(secenekler):
            return int(c)


def sayi_listesi(soru):
    metin = input(f"{soru} (boşlukla ayır): ").replace(",", " ").replace(";", " ")
    return [float(x) for x in metin.split()]


def grafik_sor():
    return input("Grafik çizilsin mi? (e/h) [h]: ").strip().lower().startswith("e")


# ======================================================================== KİRİŞ
def kiris_menu():
    print("\nBirimler: uzunluk m, kuvvet N, yayılı yük N/m, moment N·m. Aşağı yük pozitif.")
    L = sayi("Kiriş boyu L (m)")
    tip = secim("Mesnet", ["Basit mesnetli (iki ucu)", "Basit mesnetli (mesnet konumlarını ben vereyim)", "Konsol (sol uç ankastre)"])
    if tip == 0:
        return
    k = K.Kiris(L=L, mesnet="konsol" if tip == 3 else "basit")
    if tip == 2:
        k.a = sayi("Sol mesnet x", 0); k.b = sayi("Sağ mesnet x", L)
    while True:
        y = secim("Yük ekle", ["Tekil yük", "Düzgün yayılı yük", "Moment (kuvvet çifti)", "Bitti, hesapla"])
        if y == 1:
            k.tekil.append(K.TekilYuk(sayi("  x (m)"), sayi("  P (N)")))
        elif y == 2:
            k.yayili.append(K.YayiliYuk(sayi("  başlangıç x1 (m)", 0), sayi("  bitiş x2 (m)", L), sayi("  q (N/m)")))
        elif y == 3:
            k.moment.append(K.MomentYuku(sayi("  x (m)"), sayi("  M0 (N·m, saat tersi +)")))
        else:
            break
    t = k.tepkiler()
    print()
    if k.mesnet == "basit":
        print(f"R_A = {t[0]:.2f} N   (x = {k.a})")
        print(f"R_B = {t[1]:.2f} N   (x = {k.b})")
    else:
        print(f"Ankastre tepki: R = {t[0]:.2f} N,  M = {t[1]:.2f} N·m (saat tersi)")
    x, M = k.maks_moment()
    xs, V, _ = k.diyagram()
    print(f"En büyük |V| = {max(abs(v) for v in V):.2f} N")
    print(f"En büyük |M| = {abs(M):.2f} N·m  (x = {x:.3f} m)")

    E = I = None
    if input("\nKesit ve malzeme girip gerilme/sehim hesaplansın mı? (e/h) [e]: ").strip().lower() != "h":
        ks = secim("Kesit", ["Dikdörtgen", "Dolu daire", "Boru", "I profil"])
        if ks == 1:
            A, I, c = K.dikdortgen(sayi("  genişlik b (mm)") / 1000, sayi("  yükseklik h (mm)") / 1000)
        elif ks == 2:
            A, I, c = K.daire(sayi("  çap d (mm)") / 1000)
        elif ks == 3:
            A, I, c = K.boru(sayi("  dış çap D (mm)") / 1000, sayi("  iç çap d (mm)") / 1000)
        elif ks == 4:
            A, I, c = K.I_profil(*(sayi(f"  {n} (mm)") / 1000 for n in ("başlık genişliği b", "yükseklik h", "başlık kalınlığı tf", "gövde kalınlığı tw")))
        else:
            ks = 0
        if ks:
            E = sayi("  Elastisite modülü E (GPa, çelik 200, alüminyum 70)", 200) * 1e9
            sigma = K.egilme_gerilmesi(abs(M), I, c)
            _, y = k.sehim(E, I)
            print(f"\nI = {I:.4e} m⁴,  W = I/c = {I / c:.4e} m³")
            print(f"σ_max = M·c/I = {sigma / 1e6:.2f} MPa")
            akma = sayi("  Malzemenin akma gerilmesi (MPa, S235 için 235)", 235)
            print(f"Emniyet katsayısı n = {akma * 1e6 / sigma:.2f}")
            print(f"En büyük sehim = {max(y, key=abs) * 1000:.3f} mm")
    if grafik_sor():
        K.diyagram_ciz(k, E, I)


# ======================================================================== DİF. DENKLEM
def dd_menu():
    s = secim("Diferansiyel denklemler", [
        "y' + a·y = b  (1. mertebe, analitik)",
        "a·y'' + b·y' + c·y = 0  (2. mertebe, analitik + sönüm türü)",
        "dy/dt = f(t, y)  (sayısal: Euler ve RK4 karşılaştırma)",
        "a·y'' + b·y' + c·y = F(t)  (zorlanmış titreşim, sayısal)",
    ])
    if s == 1:
        a, b, y0 = sayi("a"), sayi("b"), sayi("y(0)")
        f, formul = DD.birinci_mertebe(a, b, y0)
        print("Çözüm:", formul)
        if a > 0:
            print(f"Zaman sabiti τ = 1/a = {1 / a:.4g},  kararlı değer = {b / a:.4g}")
        t = sayi("Hangi t için değer", 1)
        print(f"y({t:g}) = {f(t):.6g}")
    elif s == 2:
        a, b, c = sayi("a", 1), sayi("b"), sayi("c")
        y0, v0 = sayi("y(0)", 1), sayi("y'(0)", 0)
        r = DD.ikinci_mertebe(a, b, c, y0, v0)
        print(f"Karakteristik denklem: {a:g}r² + {b:g}r + {c:g} = 0")
        print("Kökler:", ", ".join(f"{k:.4g}" for k in r.kokler))
        print("Tür:", r.tur)
        if r.wn:
            print(f"Doğal frekans ωn = {r.wn:.4g} rad/s,  sönüm oranı ζ = {r.zeta:.4g}")
        print("Çözüm:", r.formul)
        if grafik_sor():
            import matplotlib.pyplot as plt
            ts = [i * 0.01 for i in range(int(sayi("Son zaman", 10) * 100))]
            plt.plot(ts, [r.fonksiyon(t) for t in ts]); plt.grid(True); plt.title(r.tur); plt.show()
    elif s == 3:
        ifade = input("f(t, y) = ").strip() or "-2*y + sin(t)"
        t0, y0, ts_, h = sayi("t0", 0), sayi("y(t0)", 1), sayi("son t", 5), sayi("adım h", 0.1)
        te, ye = DD.ifadeden_coz(ifade, t0, y0, ts_, h, "euler")
        tr, yr = DD.ifadeden_coz(ifade, t0, y0, ts_, h, "rk4")
        print(f"\n{'t':>8} {'Euler':>14} {'RK4':>14}")
        adim = max(1, len(tr) // 10)
        for i in range(0, len(tr), adim):
            print(f"{tr[i]:8.3f} {ye[i]:14.6f} {yr[i]:14.6f}")
        if grafik_sor():
            import matplotlib.pyplot as plt
            plt.plot(te, ye, "--", label="Euler"); plt.plot(tr, yr, label="RK4")
            plt.legend(); plt.grid(True); plt.title(f"y' = {ifade}"); plt.show()
    elif s == 4:
        a, b, c = sayi("a (kütle)", 1), sayi("b (sönüm)", 0.5), sayi("c (yay)", 4)
        F = input("F(t) [örn: 2*cos(2*t)]: ").strip() or "0"
        ts, ys = DD.ikinci_mertebe_sayisal(a, b, c, sayi("y(0)", 0), sayi("y'(0)", 0), sayi("son t", 20), 0.005, F)
        print(f"Son konum y({ts[-1]:.2f}) = {ys[-1][0]:.5g},  en büyük |y| = {max(abs(v[0]) for v in ys):.5g}")
        if grafik_sor():
            import matplotlib.pyplot as plt
            plt.plot(ts, [v[0] for v in ys]); plt.grid(True); plt.title(f"F(t) = {F}"); plt.show()


# ======================================================================== İSTATİSTİK
def ist_menu():
    s = secim("İstatistik", ["Tanımlayıcı istatistik", "Binom", "Poisson", "Normal dağılım",
                             "Ortalama için güven aralığı", "z testi", "Doğrusal regresyon"])
    if s == 1:
        o = ST.ozet(sayi_listesi("Veriler"))
        for k, v in o.items():
            print(f"  {k:<22}: {v:.4f}" if isinstance(v, float) else f"  {k:<22}: {v}")
    elif s == 2:
        n, p, k = int(sayi("n")), sayi("p"), int(sayi("k"))
        print(f"P(X = {k}) = {ST.binom_pmf(n, p, k):.5f}")
        print(f"P(X ≤ {k}) = {ST.binom_cdf(n, p, k):.5f}")
        print(f"P(X ≥ {k}) = {1 - ST.binom_cdf(n, p, k - 1) if k > 0 else 1:.5f}")
        print(f"E[X] = np = {n * p:.4g},  Var = np(1-p) = {n * p * (1 - p):.4g}")
    elif s == 3:
        lam, k = sayi("λ"), int(sayi("k"))
        print(f"P(X = {k}) = {ST.poisson_pmf(lam, k):.5f},  P(X ≤ {k}) = {ST.poisson_cdf(lam, k):.5f}")
    elif s == 4:
        mu, sg = sayi("μ", 0), sayi("σ", 1)
        a, b = sayi("alt sınır a (yoksa -1e9)", -1e9), sayi("üst sınır b (yoksa 1e9)", 1e9)
        za, zb = (a - mu) / sg, (b - mu) / sg
        print(f"z1 = {za:.3f}, z2 = {zb:.3f}")
        print(f"P(a < X < b) = Φ(z2) − Φ(z1) = {ST.normal_cdf(b, mu, sg) - ST.normal_cdf(a, mu, sg):.5f}")
    elif s == 5:
        veri = sayi_listesi("Veriler")
        g = sayi("Güven düzeyi (0.90 / 0.95 / 0.99)", 0.95)
        sig = input("σ biliniyor mu? Değerini gir, bilinmiyorsa boş bırak: ").strip()
        r = ST.ortalama_guven_araligi(veri, g, float(sig) if sig else None)
        print(f"x̄ = {r['ortalama']:.4f},  {r['yontem']} kritik = {r['kritik']:.3f},  hata payı = {r['hata_payi']:.4f}")
        print(f"%{g * 100:.0f} güven aralığı: ({r['alt']:.4f}, {r['ust']:.4f})")
    elif s == 6:
        r = ST.z_testi(sayi("örnek ortalaması"), sayi("μ0"), sayi("σ"), int(sayi("n")), sayi("α", 0.05),
                       input("Yön (iki/buyuk/kucuk) [iki]: ").strip() or "iki")
        print(f"z = {r['z']:.4f},  p = {r['p_degeri']:.5f}  ->  {r['yorum']}")
    elif s == 7:
        x, y = sayi_listesi("x değerleri"), sayi_listesi("y değerleri")
        r = ST.dogrusal_regresyon(x, y)
        print(f"y = {r['a']:.4f} + {r['b']:.4f}·x,   r = {r['r']:.4f},   r² = {r['r2']:.4f}")


# ======================================================================== DEVRE
def devre_menu():
    s = secim("Elektronik", ["Seri / paralel direnç", "Gerilim bölücü", "Gerilim bölücü tasarla",
                             "LED direnci", "RC / RL zaman sabiti", "RLC rezonans", "Op-amp kazancı",
                             "Direnç renk kodu çöz", "Direnç renk kodu bul"])
    if s == 1:
        R = sayi_listesi("Dirençler (Ω)")
        print(f"Seri: {DV.okunakli(DV.seri(*R))},  Paralel: {DV.okunakli(DV.paralel(*R))}")
    elif s == 2:
        Vin, R1, R2 = sayi("Vin (V)"), sayi("R1 üst (Ω)"), sayi("R2 alt (Ω)")
        yuk = sayi("Yük direnci (Ω, yoksa 0)", 0)
        print(f"Vout = {DV.gerilim_bolucu(Vin, R1, R2, yuk or None):.4f} V")
    elif s == 3:
        r = DV.bolucu_tasarla(sayi("Vin (V)"), sayi("İstenen Vout (V)"))
        print(f"R1 = {DV.okunakli(r['R1'])}, R2 = {DV.okunakli(r['R2'])} -> Vout = {r['Vout']:.4f} V (hata %{r['hata_%']:.2f})")
    elif s == 4:
        r = DV.led_direnci(sayi("Besleme (V)", 5), sayi("LED gerilimi (V)", 2), sayi("Akım (mA)", 15) / 1000)
        print(f"Hesaplanan {r['R_hesap']:.1f} Ω -> standart {DV.okunakli(r['R_standart'])}, "
              f"akım {r['I_gercek_mA']:.1f} mA, güç {r['guc_mW']:.1f} mW")
    elif s == 5:
        if input("RC mi RL mi? [rc]: ").strip().lower() == "rl":
            r = DV.rl(sayi("R (Ω)"), sayi("L (mH)") / 1000)
        else:
            r = DV.rc(sayi("R (Ω)"), sayi("C (µF)") / 1e6)
        print(f"τ = {r['tau']:.4g} s, 5τ = {r['5tau']:.4g} s, kesim frekansı = {r['fc_Hz']:.4g} Hz")
    elif s == 6:
        r = DV.rlc_rezonans(sayi("L (mH)") / 1000, sayi("C (µF)") / 1e6, sayi("R (Ω, yoksa 0)", 0) or None)
        print(", ".join(f"{k} = {v:.4g}" for k, v in r.items()))
    elif s == 7:
        Rf, R = sayi("Rf (Ω)"), sayi("Rin veya Rg (Ω)")
        print(f"Eviren: {DV.opamp_eviren(Rf, R):.4g},  Evirmeyen: {DV.opamp_evirmeyen(Rf, R):.4g}")
    elif s == 8:
        bantlar = input("Renkler (ör: sarı mor kırmızı altın): ").split()
        r = DV.renk_kodundan(*bantlar)
        print(f"{DV.okunakli(r['ohm'])} ±%{r['tolerans_%']}")
    elif s == 9:
        print(" ".join(DV.renk_koduna(sayi("Direnç (Ω)"))))


def main():
    print("MÜHENDİSLİK HESAP ARACI  (çıkmak için 0)")
    menuler = [("Kiriş analizi (statik-mukavemet)", kiris_menu), ("Diferansiyel denklemler", dd_menu),
               ("Olasılık ve istatistik", ist_menu), ("Elektronik devre hesapları", devre_menu)]
    while True:
        s = secim("Ana menü", [m[0] for m in menuler])
        if s == 0:
            return 0
        try:
            menuler[s - 1][1]()
        except (ValueError, ZeroDivisionError) as h:
            print("Hata:", h)
        except KeyboardInterrupt:
            print()


if __name__ == "__main__":
    sys.exit(main())
