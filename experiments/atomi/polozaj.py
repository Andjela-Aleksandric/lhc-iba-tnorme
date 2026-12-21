"""Broj negativnih atoma prema broju potvrdjenih atributa s (rukopis, poglavlja 21 do 23).

Uzima se 81 vrednost konjunktivnosti od 1 do 1,5, clanovi koji ispunjavaju W <= T <= M,
10.000 uniformnih ulaza po dimenziji (seme 2026, prvih n od sest nizova), prag -1e-10.

Pokretanje iz korena repozitorijuma:  python -m experiments.atomi.polozaj
"""
from pathlib import Path
import numpy as np, pandas as pd
from multiprocessing import Pool
from tnorme import FAM, TL
from n_arno import atoms, nary_assoc
from poredjenje import param_for_alpha

TOL = 1e-10
ALPHE = np.round(1 + 0.00625 * np.arange(81), 5)
X = np.random.default_rng(2026).random((6, 10_000))
G = np.unique(np.concatenate([1 - np.logspace(-8, 0, 4000), np.linspace(0, 1, 4001)]))

def iznad_w(f, p):
    """Binarni uslov na dijagonali, sa pojacanjem uz (1,1)."""
    return (f(G, G, p) - TL(G, G)).min() >= -1e-12

def posao(arg):
    fam, a = arg
    p = param_for_alpha(fam, a)
    if p is None:
        return fam, "nema clana", None
    if not iznad_w(FAM[fam]["f"], p):
        return fam, "ispod W", None
    T = nary_assoc(FAM[fam]["f"], p)
    out = {}
    for n in range(2, 7):
        neg = atoms(T, X[:n]) < -TOL
        s = np.array([bin(m).count("1") for m in range(2 ** n)])
        out[n] = [int(neg[s == k].sum()) for k in range(n + 1)] + [int(neg.any(0).sum())]
    return fam, "ok", out

if __name__ == "__main__":
    with Pool() as P:
        res = P.map(posao, [(f, a) for f in FAM for a in ALPHE], chunksize=1)
    for st in ("nema clana", "ispod W", "ok"):
        print(st, sum(r[1] == st for r in res))
    ok = [r for r in res if r[1] == "ok"]
    for f in FAM:
        rr = [r[2] for r in ok if r[0] == f]
        print(f"{f:16s} clanova {len(rr):3d}  sa prekrsajem n=2..6:", [sum(r[n][-1] > 0 for r in rr) for n in range(2, 7)])
    rows = []
    for n in range(2, 7):
        t = np.sum([r[2][n] for r in ok], axis=0)
        rows += [dict(n=n, s=s, negativnih_atoma=int(k), spornih_ulaza_n=int(t[-1])) for s, k in enumerate(t[:-1])]
        print(f"n={n} atoma po s=0..n: {t[:-1].tolist()}  spornih ulaza: {t[-1]}")
    pd.DataFrame(rows).to_csv(Path(__file__).resolve().parent / "polozaj.csv", index=False)
