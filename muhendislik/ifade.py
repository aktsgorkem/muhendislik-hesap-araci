"""Kullanıcının yazdığı matematik ifadelerini GÜVENLİ şekilde hesaplar.

`eval()` doğrudan kullanılırsa ifade bilgisayarda her şeyi çalıştırabilir. Burada ifade
önce ayrıştırılır (ast) ve sadece sayılar, + - * / **, izin verilen fonksiyonlar ve
değişken adları kabul edilir.
"""
import ast
import math

IZINLI_FONKSIYON = {
    "sin": math.sin, "cos": math.cos, "tan": math.tan, "exp": math.exp, "log": math.log,
    "ln": math.log, "sqrt": math.sqrt, "abs": abs, "asin": math.asin, "acos": math.acos,
    "atan": math.atan, "sinh": math.sinh, "cosh": math.cosh, "tanh": math.tanh,
}
SABITLER = {"pi": math.pi, "e": math.e}
IZINLI_DUGUM = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Constant, ast.Name, ast.Load,
                ast.Call, ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.USub, ast.UAdd, ast.Mod)


def derle(ifade: str, degiskenler=("t", "y")):
    """ifadeyi kontrol edip f(**degerler) fonksiyonuna çevirir. '^' de üs olarak kabul edilir."""
    agac = ast.parse(ifade.replace("^", "**"), mode="eval")
    for d in ast.walk(agac):
        if not isinstance(d, IZINLI_DUGUM):
            raise ValueError(f"İfadede izin verilmeyen öğe: {type(d).__name__}")
        if isinstance(d, ast.Name) and d.id not in IZINLI_FONKSIYON and d.id not in SABITLER \
                and d.id not in degiskenler:
            raise ValueError(f"Bilinmeyen ad: {d.id} (kullanılabilir: {', '.join(degiskenler)})")
        if isinstance(d, ast.Call) and not (isinstance(d.func, ast.Name) and d.func.id in IZINLI_FONKSIYON):
            raise ValueError("Sadece izin verilen matematik fonksiyonları çağrılabilir")
    kod = compile(agac, "<ifade>", "eval")
    ortam = {"__builtins__": {}, **IZINLI_FONKSIYON, **SABITLER}

    def f(**degerler):
        return eval(kod, ortam, degerler)       # ağaç yukarıda denetlendi
    return f
