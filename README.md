# Mühendislik Hesap Aracı (Python)

Bu dönemki derslerin hesaplarını yapan, menülü bir Python programı ve aynı zamanda
kendi kodunda kullanabileceğin bir kütüphane. **Kâğıtta çözdüğün sorunun sonucunu kontrol etmek** için ideal.

| Modül | Ders | Neler var |
|---|---|---|
| `kiris.py` | Statik – Mukavemet | Basit mesnetli / konsol / çıkmalı kiriş; tekil, yayılı ve moment yükleri; mesnet tepkileri, **kesme ve moment diyagramı**, dikdörtgen / daire / boru / I profil kesit, eğilme gerilmesi, emniyet katsayısı, **sehim (elastik eğri)** |
| `dif_denklem.py` | Diferansiyel Denklemler | 1. mertebe lineer analitik çözüm; 2. mertebe sabit katsayılı denklemde karakteristik kökler, **aşırı / kritik / az sönümlü** ayrımı, ωn ve ζ; **Euler ve RK4** sayısal çözüm; zorlanmış titreşim |
| `istatistik.py` | Olasılık ve İstatistik | Ortalama, medyan, mod, varyans, çeyrekler; binom, Poisson, geometrik, hipergeometrik, normal, üstel; **t tablosu**; güven aralığı (z / t), oran için güven aralığı, z testi, doğrusal regresyon |
| `devre.py` | Elektronik | Seri / paralel, yüklü gerilim bölücü, **standart dirençlerle bölücü tasarımı**, LED direnci, RC / RL, RLC rezonans, op-amp kazancı, **renk kodu** çözme ve üretme |

Hesaplar sadece Python'un `math` modülüyle yapılır; grafikler için `matplotlib` gerekir.

## Kurulum ve çalıştırma

```bash
pip install -r requirements.txt
python -m muhendislik
```

Menüden konuyu seç, değerleri gir. Örnek oturum:

```
== Ana menü ==
  1) Kiriş analizi (statik-mukavemet)
...
Kiriş boyu L (m): 4
...
R_A = 6250.00 N   (x = 0.0)
R_B = 3750.00 N   (x = 4)
En büyük |M| = 9375.00 N·m  (x = 1.500 m)
σ_max = M·c/I = 14.06 MPa
Emniyet katsayısı n = 16.71
En büyük sehim = -0.920 mm
```

## Kütüphane olarak kullanmak

```python
from muhendislik import kiris as K

k = K.Kiris(L=6, yayili=[K.YayiliYuk(0, 6, 5000)], tekil=[K.TekilYuk(2, 8000)])
print(k.tepkiler())                 # (R_A, R_B)
print(k.maks_moment())              # (x, M)
A, I, c = K.I_profil(0.1, 0.2, 0.0085, 0.0056)
K.diyagram_ciz(k, E=200e9, I=I)     # kesme, moment ve sehim grafikleri
```

```python
from muhendislik import dif_denklem as DD
r = DD.ikinci_mertebe(1, 0.5, 4, y0=1, v0=0)
print(r.tur, r.wn, r.zeta)          # Az sönümlü salınım, 2.0, 0.125
print(r.formul)
```

```python
from muhendislik import istatistik as ST, devre as DV
ST.ortalama_guven_araligi([12.1, 11.8, 12.4, 12.0, 11.9, 12.2], 0.95)
DV.renk_kodundan("sarı", "mor", "kırmızı", "altın")   # {'ohm': 4700, 'tolerans_%': 5}
```

## Testler

27 test, sonuçları ders kitabındaki formüllerle karşılaştırır (ör. basit kirişte ortadan yük için
sehim = PL³/48EI, yayılı yükte 5qL⁴/384EI, konsolda PL³/3EI; analitik ve RK4 çözümünün aynı çıkması).

```bash
pip install pytest
python -m pytest -v
```

## Güvenlik notu

Diferansiyel denklem menüsünde `f(t, y)` ifadesini sen yazıyorsun. Program bunu Python'un `eval`'ine
doğrudan vermez: önce ayrıştırıp sadece sayılara, işlemlere ve `sin`, `exp`, `sqrt` gibi matematik
fonksiyonlarına izin verir (`muhendislik/ifade.py`).

## Formüller

Kullanılan formüllerin açıklaması ve işaret kuralları: [`docs/formuller.md`](docs/formuller.md)
