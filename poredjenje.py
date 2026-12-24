"""Poredjenje parametarskih t-normi sa linearnim baseline-om (LHC na M-P, P-W mesavina, W-D mesavina).

Usklađivanje parametara: dve t-norme su "na istom mestu" kada imaju istu konjunktivnost alpha = 2 - 3V
Za svaku vrednost parametra baseline-a racuna se N agregacija nad istim slucajnim parovima (a, b).
"""
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import brentq
from tnorme import *

OVDE = Path(__file__).resolve().parent

def postavi_mrezu(G=1000):
    """Symmetry-adapted Gauss-Legendre quadrature on 0 <= x <= y <= 1.

    For symmetric operators, the square integral is twice the integral over
    the triangle x<=y. The map y=x+(1-x)s has Jacobian (1-x), moving the
    diagonal kink of minimum-based operators to the boundary.
    """
    global GX, GY, GW
    nodes, weights = np.polynomial.legendre.leggauss(int(G))
    g = (nodes + 1.0) / 2.0
    w = weights / 2.0
    X, S = np.meshgrid(g, g, indexing="ij")
    Y = X + (1.0-X)*S
    W = 2.0 * np.outer(w, w) * (1.0-X)
    GX, GY, GW = X.ravel(), Y.ravel(), W.ravel()

postavi_mrezu()

def V(f, p):
    values = np.asarray(f(GX, GY, p), dtype=float)
    if values.shape != GX.shape or not np.all(np.isfinite(values)):
        raise ValueError("Operator returned invalid values during integration.")
    return float(np.dot(GW, values))
def andness(f, p): return 2.0 - 3.0 * V(f, p)

N = 1_000_000                              # broj agregacija po vrednosti parametra

INTERVALI = {
    "M-P": dict(base=lhc,    lo=TP, hi=TM, a0=1.00, a1=1.25, ime="LHC"),
    "P-W": dict(base=mix_PW, lo=TL, hi=TP, a0=1.25, a1=1.50, ime="(1-mu)P+muW"),
    "W-D": dict(base=mix_WD, lo=TD, hi=TL, a0=1.50, a1=2.00, ime="(1-nu)W+nuD"),
}
SPEC_ALPHA = {"M": 1.0, "P": 1.25, "W": 1.5, "D": 2.0}

# andness na krajevima opsega svake familije (za proveru pokrivenosti)
U_LO, U_HI = 1e-7, 1 - 1e-7
def alpha_u(fam, u): return andness(FAM[fam]["f"], FAM[fam]["to_p"](u))

def param_for_alpha(fam, a):
    F = FAM[fam]
    for k, v in F["special"].items():
        if abs(SPEC_ALPHA[k] - a) < 1e-12:
            return v
    lo, hi = alpha_u(fam, U_LO), alpha_u(fam, U_HI)
    if not (min(lo, hi) + 1e-6 < a < max(lo, hi) - 1e-6):
        return None
    u = brentq(lambda u: alpha_u(fam, u) - a, U_LO, U_HI, xtol=1e-13, rtol=1e-13)
    return float(F["to_p"](u))

if __name__ == "__main__":
    rng = np.random.default_rng(2026)
    A = rng.random(N); B = rng.random(N)   # isti parovi za ceo interval i sve familije
    ts = np.round(np.linspace(0, 1, 41), 4)
    rows = []
    # opsezi andness za svaku familiju
    opseg = {f: (alpha_u(f, U_LO), alpha_u(f, U_HI)) for f in FAM}
    print(json.dumps(opseg, indent=1))
    WAB = TL(A, B)
    for iv, I in INTERVALI.items():
        Tlo, Thi = I["lo"](A, B), I["hi"](A, B)
        span = np.mean(np.abs(Thi - Tlo))
        for t in ts:
            a = I["a0"] + t * (I["a1"] - I["a0"])
            TB = I["base"](A, B, t)
            mB = np.mean(TB)
            for fam in FAM:
                p = param_for_alpha(fam, a)
                if p is None:
                    continue
                Tf = FAM[fam]["f"](A, B, p)
                d = Tf - TB
                rows.append(dict(interval=iv, t=t, alpha=a, familija=fam, parametar=p,
                                 alpha_fam=andness(FAM[fam]["f"], p),
                                 rel_proc=100 * np.mean(np.abs(d)) / mB if mB > 0 else np.nan,
                                 norm_proc=100 * np.mean(np.abs(d)) / span,
                                 sr_razlika=np.mean(d), max_aps=np.max(np.abs(d)),
                                 udeo_ispod_W=np.mean(Tf < WAB - 1e-12),
                                 udeo_van_intervala=np.mean((Tf < Tlo - 1e-12) | (Tf > Thi + 1e-12)),
                                 sr_baseline=mB))
        print(iv, "gotovo", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OVDE / "rezultati_poredjenja.csv", index=False)
    print(df.groupby(["interval", "familija"])[["rel_proc", "norm_proc", "max_aps", "udeo_ispod_W"]].agg(["mean", "max"]).round(3).to_string())
