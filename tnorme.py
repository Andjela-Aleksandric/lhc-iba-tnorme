"""Parametarske familije t-normi (Klement, Mesiar i Pap 2000, pogl. 4) i baseline interpolacije.

Svaka familija je data funkcijom T(x, y, p) koja radi nad numpy nizovima.
Granicni slucajevi parametara vracaju tacne osnovne t-norme.
"""
import numpy as np

# ---------- osnovne t-norme ----------
def TM(x, y): return np.minimum(x, y)
def TP(x, y): return x * y
def TL(x, y): return np.maximum(x + y - 1.0, 0.0)
def TD(x, y): return np.where(np.maximum(x, y) >= 1.0, np.minimum(x, y), 0.0)


# ---------- familije ----------
def schweizer_sklar(x, y, lam):
    if lam == -np.inf: return TM(x, y)
    if lam == 0: return TP(x, y)
    if lam == np.inf: return TD(x, y)
    with np.errstate(all="ignore"):
        if lam < 0:
            # x^lam + y^lam - 1 >= 1 > 0, racunamo preko logaritma radi stabilnosti
            lx, ly = lam * np.log(x), lam * np.log(y)
            s = np.logaddexp(lx, ly)
            # log(e^s - 1) = s + log(1 - e^{-s})
            v = s + np.log(-np.expm1(-s))
            out = np.exp(v / lam)
            return np.where((x > 0) & (y > 0), out, 0.0)
        a, b = np.minimum(x, y), np.maximum(x, y)
        # u = a^lam + b^lam - 1 = a^lam - (1 - b^lam), bez gubitka tacnosti kada je b = 1
        u = np.power(a, lam) + np.expm1(lam * np.log(b))
        return np.power(np.maximum(u, 0.0), 1.0 / lam)


def hamacher(x, y, lam):
    if lam == np.inf: return TD(x, y)
    with np.errstate(all="ignore"):
        den = lam + (1.0 - lam) * (x + y - x * y)
        out = x * y / den
    return np.where(den > 0, out, 0.0)


def frank(x, y, s):
    if s == 0: return TM(x, y)
    if s == 1: return TP(x, y)
    if s == np.inf: return TL(x, y)
    L = np.log(s)
    if abs(L) <= 1:                            # blizu proizvoda, bez gubitka tacnosti
        return np.log1p(np.expm1(L * x) * np.expm1(L * y) / np.expm1(L)) / L
    with np.errstate(all="ignore"):
        if L < 0:
            th = -L
            la = -th * x + np.log(-np.expm1(-th * y))
            lb = -th * y + np.log(-np.expm1(-th * (1.0 - y)))
            num = np.logaddexp(la, lb)
            return np.clip(-(num - np.log(-np.expm1(-th))) / th, 0.0, 1.0)
        def le(t):  # log(e^{L t} - 1)
            return L * t + np.log(-np.expm1(-L * t))
        lr = le(x) + le(y) - le(1.0)
        return np.clip(np.logaddexp(0.0, lr) / L, 0.0, 1.0)


def yager(x, y, lam):
    if lam == 0: return TD(x, y)
    if lam == np.inf: return TM(x, y)
    with np.errstate(all="ignore"):
        a, b = 1.0 - x, 1.0 - y
        la = lam * np.log(a); lb = lam * np.log(b)
        r = np.exp(np.logaddexp(la, lb) / lam)
    return np.maximum(1.0 - r, 0.0)


def dombi(x, y, lam):
    if lam == 0: return TD(x, y)
    if lam == np.inf: return TM(x, y)
    with np.errstate(all="ignore"):
        u = lam * (np.log1p(-x) - np.log(x))
        v = lam * (np.log1p(-y) - np.log(y))
        ls = np.logaddexp(u, v) / lam
        out = 1.0 / (1.0 + np.exp(ls))
    return np.where((x > 0) & (y > 0), out, 0.0)


def sugeno_weber(x, y, lam):
    if lam == -1: return TD(x, y)
    if lam == np.inf: return TP(x, y)
    return np.maximum((x + y - 1.0 + lam * x * y) / (1.0 + lam), 0.0)


def aczel_alsina(x, y, lam):
    if lam == 0: return TD(x, y)
    if lam == np.inf: return TM(x, y)
    with np.errstate(all="ignore"):
        u = lam * np.log(-np.log(x))
        v = lam * np.log(-np.log(y))
        out = np.exp(-np.exp(np.logaddexp(u, v) / lam))
    return np.where((x > 0) & (y > 0), out, 0.0)


def mayor_torrens(x, y, lam):
    if lam == 0: return TM(x, y)
    inside = (x <= lam) & (y <= lam)
    return np.where(inside, np.maximum(x + y - lam, 0.0), np.minimum(x, y))


# ---------- linearne interpolacije (baseline) ----------
def lhc(x, y, lam):            # (1-lam) M + lam P   na intervalu M-P
    return (1 - lam) * TM(x, y) + lam * TP(x, y)

def mix_PW(x, y, mu):          # (1-mu) P + mu W     na intervalu P-W
    return (1 - mu) * TP(x, y) + mu * TL(x, y)

def mix_WD(x, y, nu):          # (1-nu) W + nu D     na intervalu W-D
    return (1 - nu) * TL(x, y) + nu * TD(x, y)


def _exp_tan_parameter(u):
    """Stable monotone map (0,1)->[0,infinity], allowing endpoint under/overflow."""
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        return np.exp(np.tan(np.pi * (u - 0.5)))


# Familije: ime, funkcija, preslikavanje u in (0,1) -> parametar (monotono),
# vrednosti parametra u krajevima, i tacke u kojima se dobijaju M, P, W, D.
FAM = {
    "Schweizer-Sklar": dict(f=schweizer_sklar, sym="T^{SS}_{\\lambda}",
                            to_p=lambda u: np.tan(np.pi * (u - 0.5)),   # (-inf, inf)
                            special={"M": -np.inf, "P": 0.0, "W": 1.0, "D": np.inf}),
    "Hamacher": dict(f=hamacher, sym="T^{H}_{\\lambda}",
                     to_p=lambda u: u / (1 - u),                        # (0, inf)
                     special={"P": 1.0, "D": np.inf}),
    "Frank": dict(f=frank, sym="T^{F}_{\\lambda}",
                  to_p=_exp_tan_parameter,     # (0, inf)
                  special={"M": 0.0, "P": 1.0, "W": np.inf}),
    "Yager": dict(f=yager, sym="T^{Y}_{\\lambda}",
                  to_p=lambda u: np.exp(np.tan(np.pi * (u - 0.5))),
                  special={"D": 0.0, "W": 1.0, "M": np.inf}),
    "Dombi": dict(f=dombi, sym="T^{D}_{\\lambda}",
                  to_p=lambda u: np.exp(np.tan(np.pi * (u - 0.5))),
                  special={"D": 0.0, "M": np.inf}),
    "Sugeno-Weber": dict(f=sugeno_weber, sym="T^{SW}_{\\lambda}",
                         to_p=lambda u: -1 + u / (1 - u),               # (-1, inf)
                         special={"D": -1.0, "W": 0.0, "P": np.inf}),
    "Aczel-Alsina": dict(f=aczel_alsina, sym="T^{AA}_{\\lambda}",
                         to_p=lambda u: np.exp(np.tan(np.pi * (u - 0.5))),
                         special={"D": 0.0, "P": 1.0, "M": np.inf}),
    "Mayor-Torrens": dict(f=mayor_torrens, sym="T^{MT}_{\\lambda}",
                          to_p=lambda u: u,                             # [0, 1]
                          special={"M": 0.0, "W": 1.0}),
}
