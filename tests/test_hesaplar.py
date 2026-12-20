"""Ders kitabı formülleriyle karşılaştırmalı testler:  python -m pytest -v"""
import math
import pytest

from muhendislik import kiris as K, dif_denklem as DD, istatistik as ST, devre as DV
from muhendislik.ifade import derle

E, I = 200e9, 8e-6          # Çelik, örnek kesit


# ---------------------------------------------------------------- KİRİŞ
def test_basit_kiris_tekil_yuk():
    L, P, a = 4.0, 10000, 1.5
    k = K.Kiris(L, tekil=[K.TekilYuk(a, P)])
    Ra, Rb = k.tepkiler()
    assert Ra == pytest.approx(P * (L - a) / L) and Rb == pytest.approx(P * a / L)
    x, M = k.maks_moment()
    assert x == pytest.approx(a, abs=0.01) and M == pytest.approx(P * a * (L - a) / L, rel=1e-3)


def test_basit_kiris_yayili_yuk_ve_sehim():
    L, q = 6.0, 5000
    k = K.Kiris(L, yayili=[K.YayiliYuk(0, L, q)])
    assert k.tepkiler()[0] == pytest.approx(q * L / 2)
    assert k.maks_moment()[1] == pytest.approx(q * L ** 2 / 8, rel=1e-4)
    xs, y = k.sehim(E, I)
    assert min(y) == pytest.approx(-5 * q * L ** 4 / (384 * E * I), rel=2e-3)   # 5qL⁴/384EI


def test_ortadan_tekil_yuk_sehimi():
    L, P = 3.0, 8000
    k = K.Kiris(L, tekil=[K.TekilYuk(L / 2, P)])
    _, y = k.sehim(E, I)
    assert min(y) == pytest.approx(-P * L ** 3 / (48 * E * I), rel=2e-3)        # PL³/48EI


def test_konsol_uc_yuk():
    L, P = 2.0, 3000
    k = K.Kiris(L, mesnet="konsol", tekil=[K.TekilYuk(L, P)])
    R, M = k.tepkiler()
    assert R == pytest.approx(P) and M == pytest.approx(P * L)
    assert k.kesme_moment(0)[1] == pytest.approx(-P * L)                        # ankastrede hogging
    _, y = k.sehim(E, I)
    assert y[-1] == pytest.approx(-P * L ** 3 / (3 * E * I), rel=2e-3)          # PL³/3EI


def test_konsol_yayili():
    L, q = 2.0, 1000
    k = K.Kiris(L, mesnet="konsol", yayili=[K.YayiliYuk(0, L, q)])
    _, y = k.sehim(E, I)
    assert y[-1] == pytest.approx(-q * L ** 4 / (8 * E * I), rel=2e-3)          # qL⁴/8EI


def test_moment_yuku_sicramasi():
    L, M0 = 4.0, 2000
    k = K.Kiris(L, moment=[K.MomentYuku(2.0, M0)])
    Ra, Rb = k.tepkiler()
    assert Ra == pytest.approx(M0 / L) and Rb == pytest.approx(-M0 / L)
    assert k.kesme_moment(1.999)[1] == pytest.approx(M0 / 2, rel=1e-2)
    assert k.kesme_moment(2.001)[1] == pytest.approx(-M0 / 2, rel=1e-2)


def test_konsollu_basit_kiris_denge():
    """Mesnetler 0 ve 4 m'de, kiriş 5 m (1 m çıkma), uçta yük: denge sağlanmalı."""
    k = K.Kiris(5.0, a=0, b=4, tekil=[K.TekilYuk(5.0, 1000)])
    Ra, Rb = k.tepkiler()
    assert Ra + Rb == pytest.approx(1000) and Rb * 4 == pytest.approx(1000 * 5)
    assert k.kesme_moment(4.0)[1] == pytest.approx(-1000, rel=1e-6)            # mesnette -P·1m


def test_kesitler():
    A, I_, c = K.dikdortgen(0.1, 0.2)
    assert I_ == pytest.approx(0.1 * 0.2 ** 3 / 12) and c == 0.1
    A, I_, c = K.I_profil(0.1, 0.2, 0.0085, 0.0056)       # IPE200 yaklaşık ölçüleri
    assert 1.8e-5 < I_ < 2.0e-5


# ---------------------------------------------------------------- DİFERANSİYEL
def test_birinci_mertebe():
    f, _ = DD.birinci_mertebe(2.0, 4.0, 0.0)              # y' + 2y = 4, y(0)=0 -> 2(1-e^-2t)
    assert f(1.0) == pytest.approx(2 * (1 - math.exp(-2)))


def test_ikinci_mertebe_turleri():
    assert "Aşırı" in DD.ikinci_mertebe(1, 5, 4, 1, 0).tur
    assert "Kritik" in DD.ikinci_mertebe(1, 4, 4, 1, 0).tur
    r = DD.ikinci_mertebe(1, 0.5, 4, 1, 0)
    assert "Az sönümlü" in r.tur and r.wn == pytest.approx(2) and r.zeta == pytest.approx(0.125)
    assert "Sönümsüz" in DD.ikinci_mertebe(1, 0, 9, 1, 0).tur


@pytest.mark.parametrize("a,b,c", [(1, 5, 4), (1, 4, 4), (1, 0.5, 4), (2, 0, 8)])
def test_analitik_ve_sayisal_ayni(a, b, c):
    r = DD.ikinci_mertebe(a, b, c, 1.0, 0.5)
    ts, ys = DD.ikinci_mertebe_sayisal(a, b, c, 1.0, 0.5, 5.0, 0.001)
    for i in range(0, len(ts), 500):
        assert ys[i][0] == pytest.approx(r.fonksiyon(ts[i]), abs=1e-6)


def test_rk4_euler_hassasiyeti():
    _, ye = DD.ifadeden_coz("-y", 0, 1, 1, 0.1, "euler")
    _, yr = DD.ifadeden_coz("-y", 0, 1, 1, 0.1, "rk4")
    gercek = math.exp(-1)
    assert abs(yr[-1] - gercek) < 1e-6 < abs(ye[-1] - gercek)


def test_guvenli_ifade():
    f = derle("2*t^2 + sin(pi/2)*y", ("t", "y"))
    assert f(t=3, y=1) == pytest.approx(19)
    for kotu in ("__import__('os')", "open('x')", "().__class__", "z + 1"):
        with pytest.raises((ValueError, SyntaxError)):
            derle(kotu)


# ---------------------------------------------------------------- İSTATİSTİK
def test_ozet():
    o = ST.ozet([2, 4, 4, 4, 5, 5, 7, 9])
    assert o["ortalama"] == 5 and o["medyan"] == 4.5 and o["mod"] == [4.0]
    assert o["varyans"] == pytest.approx(32 / 7)


def test_dagilimlar():
    assert ST.binom_pmf(10, 0.1, 2) == pytest.approx(0.1937, abs=1e-4)
    assert ST.poisson_pmf(3, 5) == pytest.approx(0.1008, abs=1e-4)
    assert ST.normal_cdf(1.96) == pytest.approx(0.975, abs=1e-4)
    assert ST.normal_ters(0.975) == pytest.approx(1.96, abs=1e-3)
    assert ST.hipergeometrik_pmf(20, 5, 4, 1) == pytest.approx(math.comb(5, 1) * math.comb(15, 3) / math.comb(20, 4))


def test_guven_araligi_t():
    r = ST.ortalama_guven_araligi([12.1, 11.8, 12.4, 12.0, 11.9, 12.2], 0.95)
    assert r["kritik"] == pytest.approx(2.571) and r["alt"] == pytest.approx(11.840, abs=1e-3)


def test_t_tablo_ara_deger_ve_buyuk_df():
    assert 2.000 < ST.t_kritik(50) < 2.021
    assert ST.t_kritik(500) == pytest.approx(1.96, abs=1e-3)


def test_z_testi():
    r = ST.z_testi(52, 50, 5, 36)                         # z = 2.4
    assert r["z"] == pytest.approx(2.4) and r["H0_reddedilir"]


def test_regresyon():
    r = ST.dogrusal_regresyon([1, 2, 3, 4], [3, 5, 7, 9])
    assert r["a"] == pytest.approx(1) and r["b"] == pytest.approx(2) and r["r"] == pytest.approx(1)


# ---------------------------------------------------------------- DEVRE
def test_direnc_aglari():
    assert DV.paralel(1e3, 1e3) == pytest.approx(500)
    assert DV.gerilim_bolucu(12, 10e3, 4.7e3) == pytest.approx(3.837, abs=1e-3)
    assert DV.gerilim_bolucu(10, 10e3, 10e3, yuk=10e3) == pytest.approx(10 / 3)


def test_bolucu_tasarla():
    r = DV.bolucu_tasarla(12, 5)
    assert abs(r["hata_%"]) < 2


def test_led_ve_standart():
    r = DV.led_direnci(5, 2, 0.015)
    assert r["R_standart"] == 220 and r["I_gercek_mA"] < 15
    assert DV.standart_deger(4700) == 4700 and DV.standart_deger(5000) == 5600


def test_renk_kodu():
    assert DV.renk_kodundan("sarı", "mor", "kırmızı", "altın") == {"ohm": 4700, "tolerans_%": 5}
    assert DV.renk_koduna(4700) == ["sarı", "mor", "kırmızı", "altın"]
    assert DV.renk_koduna(10) == ["kahverengi", "siyah", "siyah", "altın"]
    assert DV.renk_kodundan(*DV.renk_koduna(220000))["ohm"] == pytest.approx(220000)


def test_rc_rlc():
    assert DV.rc(10e3, 100e-9)["fc_Hz"] == pytest.approx(159.15, abs=0.01)
    assert DV.rc_sarj(5, 1e3, 1e-3, 1.0) == pytest.approx(5 * (1 - math.exp(-1)))
    assert DV.rlc_rezonans(10e-3, 1e-6)["f0_Hz"] == pytest.approx(1591.5, abs=0.1)
