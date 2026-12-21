"""Preciziranje praga konjunktivnosti alpha*(n): najveca konjunktivnost do koje su svi atomi
nenegativni (polovljenje izmedju poslednje dopustive i prve nedopustive tacke mreze iz eksperimenta 1)."""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from zajednicko import *
import pandas as pd
from multiprocessing import Pool

import poredjenje as _p
_g = (np.arange(400) + 0.5) / 400
_X, _Y = np.meshgrid(_g, _g); _p.GX, _p.GY = _X.ravel(), _Y.ravel()   # brza kvadratura za polovljenje (tacnost alpha ~1e-6)
D = pd.read_csv(os.path.join(os.path.dirname(__file__), "rez_eksperiment1.csv"))

def dopustiv(fam, a, n):
    Tn, p = operator(fam, a)
    if Tn is None: return None
    rng = np.random.default_rng(12345 + n)
    v, _, _ = najmanji_atom(Tn, n, rng, N=20000 if n < 6 else 8000)
    return v >= -TOL

def posao(arg):
    fam, n = arg
    g = D[(D.operator == fam) & (D.n == n)].dropna(subset=["min_atom"]).sort_values("alpha")
    ok = (g.min_atom >= -TOL).values; al = g.alpha.values
    if ok.all():
        return dict(operator=fam, n=n, alpha_prag=al.max(), tip="ceo opseg")
    if not ok[0]:
        return dict(operator=fam, n=n, alpha_prag=np.nan, tip="nijedan clan")
    k = np.argmin(ok)            # prva nedopustiva
    lo, hi = al[k - 1], al[k]
    for _ in range(8):
        m = (lo + hi) / 2
        r = dopustiv(fam, m, n)
        if r: lo = m
        else: hi = m
    tip = "prag" if ok[k:].sum() == 0 else "prag (ima dopustivih iznad)"
    return dict(operator=fam, n=n, alpha_prag=(lo + hi) / 2, tip=tip, alpha_min_opsega=al.min())

if __name__ == "__main__":
    jobs = [(f, n) for f in D.operator.unique() for n in (2, 3, 4, 5, 6)]
    with Pool(4) as P:
        res = P.map(posao, jobs, chunksize=1)
    df = pd.DataFrame(res)
    df.to_csv(os.path.join(os.path.dirname(__file__), "rez_pragovi.csv"), index=False)
    print(df.to_string())
