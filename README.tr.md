# Mühendislik Hesap Aracı

*[English](README.md)*

İkinci sınıf derslerimin hesaplarını yapan menülü bir Python programı: statik ve mukavemet, diferansiyel
denklemler, olasılık ve istatistik, elektronik. Çoğunlukla kâğıtta çözdüğüm soruların cevabını kontrol etmek
için kullanıyorum, çünkü bir kiriş sorusunda yanlış bir işareti kaçırmak çok kolay. Küçük bir kütüphane olarak
kendi kodunda da kullanılabiliyor.

## İçinde neler var?

- **Kirişler** (`beam.py`): Tekil, yayılı ve moment yüklü basit, konsol ve çıkmalı kirişler. Mesnet tepkilerini,
  kesme kuvveti ve eğilme momenti diyagramlarını, dikdörtgen, daire, boru ve I kesitler için eğilme gerilmesini ve
  emniyet katsayısını, bir de sehim eğrisini veriyor.
- **Diferansiyel denklemler** (`ode.py`): Birinci mertebe lineer ve ikinci mertebe sabit katsayılı denklemlerin
  analitik çözümü; sistemin aşırı, kritik ya da az sönümlü olduğu (ωn ve ζ ile birlikte), Euler ve RK4'ün yan yana
  karşılaştırması ve zorlanmış titreşim.
- **İstatistik** (`stats.py`): Tanımlayıcı istatistik; binom, Poisson, geometrik, hipergeometrik, normal ve üstel
  dağılımlar; yerleşik t tablosu, güven aralıkları, z testi ve doğrusal regresyon.
- **Devreler** (`circuit.py`): Seri/paralel direnç, yüklü gerilim bölücü, standart direnç değerleriyle bölücü
  tasarlama, LED direnci, RC/RL, RLC rezonans, op-amp kazancı ve iki yönlü direnç renk kodu.

Bütün hesaplar Python'un `math` moduluyla yapılıyor; `matplotlib` sadece grafikler için gerekiyor.

## Çalıştırma

```bash
pip install -r requirements.txt
python -m engcalc
```

Menüden konuyu seçip değerleri giriyorsun. 1.5 m'de 10 kN yük olan, 4 m'lik basit mesnetli ve 100×200 mm
dikdörtgen çelik kesitli bir kiriş için çıktı şöyle:

```
R_A = 6250.00 N   (x = 0.0)
R_B = 3750.00 N   (x = 4.0)
Largest |M| = 9375.00 N·m  (x = 1.500 m)
σ_max = M·c/I = 14.06 MPa
Safety factor n = 16.71
Largest deflection = -0.920 mm
```

Kütüphane olarak:

```python
from engcalc import beam as B, ode as DE, circuit as C

b = B.Beam(L=6, distributed=[B.DistributedLoad(0, 6, 5000)], point=[B.PointLoad(2, 8000)])
print(b.reactions())                # (R_A, R_B)
A, I, c = B.i_section(0.1, 0.2, 0.0085, 0.0056)
B.plot_diagrams(b, E=200e9, I=I)    # kesme, moment ve sehim grafikleri

r = DE.second_order(1, 0.5, 4, y0=1, v0=0)
print(r.kind, r.wn, r.zeta)         # Underdamped oscillation (complex roots) 2.0 0.125

C.from_color_code("yellow", "violet", "red", "gold")   # {'ohm': 4700, 'tolerance_%': 5}
```

Formüller ve işaret kuralları [docs/formulas.md](docs/formulas.md) dosyasında.

## Zorlandığım kısımlar

- **İşaret kuralları.** Kuvvet çifti yükünden gelen momentin ve çıkmalı kirişin doğru işaretle çıkması, matematiğin
  kendisinden daha fazla dikkat istedi. Kural `beam.py` dosyasının en başında ve dokümanlarda yazılı.
- **Formül tablosu olmadan sehim.** Ders kitabındaki durumları koda tek tek yazmak yerine program
  `EI·y'' = M(x)` denklemini sayısal olarak integre edip sınır koşullarını uyguluyor; böylece her yük
  kombinasyonunda çalışıyor. Ders kitabındaki durumlar test olarak kullanılıyor.
- **`eval`'i körü körüne kullanmamak.** Diferansiyel denklem menüsünde `f(t, y)` ifadesini sen yazıyorsun. İfade önce
  ayrıştırılıyor ve sadece sayılara, işlemlere ve `sin`, `exp`, `sqrt` gibi fonksiyonlara izin veriliyor
  (`engcalc/expr.py`).

## Testler

```bash
pip install pytest
python -m pytest -v
```

27 test sonuçları ders kitabındaki formüllerle karşılaştırıyor; örneğin basit kirişte ortadan yük için PL³/48EI,
yayılı yük için 5qL⁴/384EI, konsol için PL³/3EI. Analitik ve RK4 çözümlerinin aynı çıktığını da kontrol ediyor.

## Sırada ne var?

Hiperstatik kirişler, kafes sistem çözücü ve çözümü adım adım PDF olarak dışa aktarmak.

---
*Bu bir öğrenme projesi. Claude adlı yapay zekâ asistanıyla birlikte yazdım ve her parçanın nasıl çalıştığını
öğrenmek için kullanıyorum.*
