"""Najveca konjunktivnost uz dozvoljenu negativnu masu N = 0,05.

rez_prag5_sr.csv   prosecno N: linearna interpolacija rezultata eksperimenta 2.
rez_prag5_max.csv  najvece N: maksimum se trazi na dijagonali, na tackama sa dve razlicite vrednosti
                   koordinata i na slucajnim tackama, uz lokalnu optimizaciju, pa polovljenje po alpha.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from zajednicko import *
import pandas as pd
from multiprocessing import Pool
import poredjenje

OVDE = os.path.dirname(os.path.abspath(__file__))
GRESKA = 0.05
ALPHA_MIN = {"Hamacher": 1.1306, "Sugeno-Weber": 1.25}      # gde familija pocinje

def tacke_masa(n):
    d = np.tile(np.linspace(0.002, 0.998, 499), (n, 1))
    v = np.linspace(0.02, 0.98, 33); A, B = (z.ravel() for z in np.meshgrid(v, v))
    dva = [np.vstack([np.tile(A, (k, 1)), np.tile(B, (n - k, 1))]) for k in range(1, n)]
    return np.concatenate([d, *dva, np.random.default_rng(n).random((n, 4000))], axis=1)

def masa(T, X): return np.maximum(-atoms(T, X), 0).sum(0)

def najveca_masa(T, n, X):
    v = masa(T, X); best = v.max()
    for k in np.argsort(-v)[:9:4]:
        r = minimize(lambda z: -masa(T, np.clip(z, 0, 1).reshape(n, 1))[0], X[:, k], method="Nelder-Mead",
                     options=dict(maxiter=250 * n, xatol=1e-7, fatol=1e-9))
        best = max(best, -r.fun)
    return best

def prag_max(arg):
    fam, n = arg
    poredjenje.postavi_mrezu(400)
    if n == 2 and fam not in ("Aczel-Alsina", "Dombi", "Hamacher"): return fam, n, 1.5
    X = tacke_masa(n); lo, hi = ALPHA_MIN.get(fam, 1.0), 1.4999
    for _ in range(14):
        m = (lo + hi) / 2
        if najveca_masa(operator(fam, m)[0], n, X) <= GRESKA: lo = m
        else: hi = m
    return fam, n, (lo + hi) / 2

def prag_sr(g):
    a, y = g.alpha.values, g.N_sr.values
    k = np.argmax(y > GRESKA)
    if not (y > GRESKA).any(): return a[-1]
    return a[k - 1] + (GRESKA - y[k - 1]) * (a[k] - a[k - 1]) / (y[k] - y[k - 1])

if __name__ == "__main__":
    E2 = pd.read_csv(os.path.join(OVDE, "rez_eksperiment2.csv")).sort_values("alpha")
    sr = pd.DataFrame([(f, n, prag_sr(g)) for (f, n), g in E2.groupby(["operator", "n"])])
    with Pool(4) as P:
        mx = pd.DataFrame(P.map(prag_max, [(f, n) for n in (6, 5, 4, 3, 2) for f in ["osnova"] + list(FAM)], chunksize=1))
    for ime, d in (("sr", sr), ("max", mx)):
        t = d.pivot(index=0, columns=1, values=2).rename_axis(index="operator", columns=None)
        t.to_csv(os.path.join(OVDE, f"rez_prag5_{ime}.csv"))
        print(ime); print(t.round(3).to_string())
