# Formüller ve İşaret Kuralları

## Kiriş

**İşaret kuralı:** x soldan sağa. Yükler aşağı pozitif girilir. Kesme kuvveti V, kesitin solundaki yukarı
kuvvetlerin toplamı. Eğilme momenti M pozitifse kiriş aşağı sarkar (alt lif çekmede). Moment yükü saat
yönünün tersi pozitif.

**Mesnet tepkileri (basit kiriş):**
```
ΣM_A = 0  →  R_B = Σ(P_i · (x_i − a)) / (b − a)
ΣF_y = 0  →  R_A = ΣP − R_B
```
Yayılı yük, bileşkesi (q·uzunluk) ortasına etkiyen tekil yük gibi alınır.

**Kesit yöntemi:** x kesitinde, solda kalan bütün kuvvetler toplanır:
```
V(x) = Σ R − Σ P − q·(yüklü uzunluk)
M(x) = Σ R·(x − x_R) − Σ P·(x − x_P) − q·l·(x − l'nin ortası) − Σ M0
```

**Eğilme gerilmesi:** `σ = M·c / I`, `W = I / c`

| Kesit | I | c |
|---|---|---|
| Dikdörtgen b×h | b·h³/12 | h/2 |
| Daire d | π·d⁴/64 | d/2 |
| Boru D, d | π·(D⁴ − d⁴)/64 | D/2 |
| I profil | b·h³/12 − (b − t_w)(h − 2t_f)³/12 | h/2 |

**Sehim:** `E·I·y'' = M(x)` iki kez sayısal olarak integre edilir (trapez kuralı).
Basit kirişte y(a) = y(b) = 0, konsolda y(0) = 0 ve y'(0) = 0 sınır koşullarıyla sabitler bulunur.

| Durum | En büyük sehim |
|---|---|
| Basit kiriş, ortada P | PL³ / 48EI |
| Basit kiriş, yayılı q | 5qL⁴ / 384EI |
| Konsol, uçta P | PL³ / 3EI |
| Konsol, yayılı q | qL⁴ / 8EI |

## Diferansiyel denklemler

**1. mertebe:** `y' + a·y = b` → `y(t) = b/a + (y0 − b/a)·e^(−a·t)`, zaman sabiti τ = 1/a

**2. mertebe:** `a·y'' + b·y' + c·y = 0` → karakteristik denklem `a·r² + b·r + c = 0`, Δ = b² − 4ac

| Δ | Kökler | Çözüm | Tür |
|---|---|---|---|
| > 0 | r1 ≠ r2 reel | C1·e^(r1 t) + C2·e^(r2 t) | Aşırı sönümlü |
| = 0 | r1 = r2 = r | (C1 + C2·t)·e^(r t) | Kritik sönümlü |
| < 0 | α ± βi | e^(αt)·(C1 cos βt + C2 sin βt) | Az sönümlü (α=0: sönümsüz) |

ωn = √(c/a), ζ = b / (2√(ac)). ζ < 1 salınım, ζ = 1 kritik, ζ > 1 aşırı sönüm.

**Euler:** `y_{n+1} = y_n + h·f(t_n, y_n)` (hata ∝ h)

**RK4:**
```
k1 = f(t, y)
k2 = f(t + h/2, y + h·k1/2)
k3 = f(t + h/2, y + h·k2/2)
k4 = f(t + h, y + h·k3)
y_{n+1} = y_n + h·(k1 + 2k2 + 2k3 + k4)/6        (hata ∝ h⁴)
```
2. mertebe denklem, y1 = y ve y2 = y' alınarak iki tane 1. mertebe denkleme çevrilip RK4 ile çözülür.

## İstatistik

- Örneklem varyansı: `s² = Σ(x − x̄)² / (n − 1)`
- Binom: `P(X = k) = C(n, k)·p^k·(1 − p)^(n − k)`, E = np, Var = np(1 − p)
- Poisson: `P(X = k) = e^(−λ)·λ^k / k!`
- Normal: `Φ(z) = ½·(1 + erf(z/√2))`, z = (x − μ)/σ
- Güven aralığı: σ biliniyorsa `x̄ ± z·σ/√n`, bilinmiyorsa `x̄ ± t(α/2, n−1)·s/√n`
- z testi: `z = (x̄ − μ0) / (σ/√n)`, p-değeri < α ise H0 reddedilir
- Regresyon: `b = Sxy / Sxx`, `a = ȳ − b·x̄`, `r = Sxy / √(Sxx·Syy)`

## Elektronik

- Gerilim bölücü: `Vout = Vin·R2 / (R1 + R2)` (yük varsa R2 yerine R2 ∥ R_yük)
- LED direnci: `R = (Vs − V_LED) / I`, bir üst standart değer seçilir (akım biraz azalır, LED korunur)
- RC: τ = RC, kesim frekansı `fc = 1 / (2πRC)`, %99 dolma ≈ 5τ
- RL: τ = L/R
- RLC rezonans: `f0 = 1 / (2π√(LC))`, seri devrede `Q = (1/R)·√(L/C)`
- Op-amp: eviren `−Rf/Rin`, evirmeyen `1 + Rf/Rg`
