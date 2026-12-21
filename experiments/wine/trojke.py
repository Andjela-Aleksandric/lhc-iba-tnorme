"""286 trojki atributa skupa Wine i cena dopustivosti na parovima sa negativnom korelacijom.

Postupak je opisan u rukopisu (odeljci 24.15 i 25.1 do 25.11). Vrednosti su u procentnim poenima.

Pokretanje iz korena repozitorijuma:  python -m experiments.wine.trojke
"""
from pathlib import Path
from itertools import combinations, product
import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import spearmanr
from sklearn.datasets import load_wine
from sklearn.model_selection import train_test_split
from granice import R
from tnorme import frank, schweizer_sklar

L2 = np.log(2.0)
nod, w = np.polynomial.legendre.leggauss(64)
U, V = np.meshgrid((nod + 1) / 2, (nod + 1) / 2)
AREA = np.outer(w, w) / 4
F = lambda x, y, z: frank(x, y, np.exp(z))
S = schweizer_sklar

def lhc2(u, v, l): return (1 - l) * np.minimum(u, v) + l * u * v
def rho(op, z): return 12 * np.sum(AREA * op(U, V, z)) - 3

def uci(loss, lo, hi):
    """Mreza, pa ograniceni optimizator oko najbolje tacke."""
    g = np.unique(np.concatenate([np.linspace(lo, hi, 129), np.linspace(max(lo, -4), min(hi, 4), 81), [lo, hi, 0.0]]))
    g = g[(g >= lo) & (g <= hi)]
    v = np.array([loss(z) for z in g]); k = int(v.argmin())
    r = minimize_scalar(loss, bounds=(g[max(k - 1, 0)], g[min(k + 1, len(g) - 1)]), method="bounded", options=dict(xatol=1e-10))
    return r.x if r.fun < v[k] else g[k]

def iz_korelacije(op, cilj, lo, hi):
    a, b = rho(op, lo), rho(op, hi)                    # opada po z
    if cilj >= a: return lo
    if cilj <= b: return hi
    return brentq(lambda z: rho(op, z) - cilj, lo, hi)

def podela(seme):
    d = load_wine()
    return train_test_split(d.data, test_size=0.3, random_state=seme, stratify=d.target)

def trojke(seme):
    tr, te = podela(seme)
    Q = np.quantile(tr, (0.25, 0.5, 0.75), axis=0)
    Atr = tr[:, :, None] <= Q.T[None]; Ate = te[:, :, None] <= Q.T[None]
    K_s = spearmanr(tr).statistic
    red = []
    for i, j, k in combinations(range(13), 3):
        K = list(product(range(3), repeat=3))
        a, b, c = (np.array([Atr[:, q, t[m]] for t in K]) for m, q in enumerate((i, j, k)))
        ta, tb, tc = (np.array([Ate[:, q, t[m]] for t in K]) for m, q in enumerate((i, j, k)))
        u, v, wq = a.mean(1), b.mean(1), c.mean(1)
        cilj = (a & b & c).mean(1); test = (ta & tb & tc).mean(1)
        rs = np.mean([K_s[i, j], K_s[i, k], K_s[j, k]])
        T = lambda op, z: op(op(u, v, z), wq, z)
        lh = lambda l: (1 - l) * np.minimum(np.minimum(u, v), wq) + l * u * v * wq
        mod = {"ucestalost": cilj, "proizvod": u * v * wq, "minimum": np.minimum(np.minimum(u, v), wq),
               "LHC_kor": lh(np.clip(1 - rs, 0, 1)), "LHC_trojke": lh(uci(lambda l: np.mean((lh(l) - cilj) ** 2), 0, 1))}
        for ime, op, hi in (("Frank", F, L2), ("SS", S, 0.5)):
            mod[ime + "_kor"] = T(op, iz_korelacije(op, rs, -64, hi))
            mod[ime + "_trojke"] = T(op, uci(lambda z: np.mean((T(op, z) - cilj) ** 2), -64, hi))
        red.append({m: 100 * np.mean(np.abs(p - test)) for m, p in mod.items()})
    return pd.DataFrame(red).mean()

def cena(seme):
    tr, te = podela(seme)
    Q = np.quantile(tr, (0.25, 0.5, 0.75), axis=0)
    out = {}
    par = [(i, j) for i, j in combinations(range(13), 2) if spearmanr(tr[:, i], tr[:, j]).statistic < 0]
    for n in (2, 3, 6):
        for ime, op, hi in (("Frank", F, 64.0 if n == 2 else np.log(1 + R[n])), ("SS", S, 1 / (n - 1))):
            g = []
            for i, j in par:
                a = (tr[:, [i]] <= Q[:, i]); b = (tr[:, [j]] <= Q[:, j])
                x, y = (q.ravel() for q in np.meshgrid(a.mean(0), b.mean(0), indexing="ij"))
                h = np.array([(a[:, p] & b[:, q]).mean() for p in range(3) for q in range(3)])
                t = np.array([((te[:, i] <= Q[p, i]) & (te[:, j] <= Q[q, j])).mean() for p in range(3) for q in range(3)])
                z = uci(lambda z: np.mean((op(x, y, z) - h) ** 2), 0.0, hi)
                g.append(100 * np.mean(np.abs(op(x, y, z) - t)))
            out[f"{ime} n={n}"] = np.mean(g)
    return pd.Series(out), len(par)

if __name__ == "__main__":
    c, m = cena(2026)
    print("Cena dopustivosti, MAE na", m, "parova\n", c.round(3).to_string())
    t = trojke(2026)
    print("\nTrojke, seme 2026\n", t.round(3).to_string())
    OUT = Path(__file__).resolve().parent
    c.rename_axis("model").rename("mae").to_csv(OUT / "cena_dopustivosti.csv", float_format="%.8f")
    t.rename_axis("model").rename("mae").to_csv(OUT / "trojke.csv", float_format="%.8f")
