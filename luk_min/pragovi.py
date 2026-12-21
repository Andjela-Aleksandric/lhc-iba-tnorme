"""Najveca konjunktivnost alpha*(n) do koje su svi atomi nenegativni, za osnovu i osam familija.

Kolona alpha_prag je konjunktivnost tacne granice parametra iz granice.py. Kolona alpha_pretraga je
nezavisna provera: polovljenje izmedju poslednje dopustive i prve nedopustive tacke iz eksperimenta 1.
Pretraga moze da promasi uzak ili sitan negativan atom, pa je ona gornja ocena granice.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from zajednicko import *
import pandas as pd
from multiprocessing import Pool
import poredjenje
from granice import parametar

OVDE = os.path.dirname(os.path.abspath(__file__))
NS = (2, 3, 4, 5, 6)

def tacna(fam, n):
    p, osnov = parametar(fam, n)
    if p is None: return 1.0, osnov
    if fam == "osnova": return 1 + p / 2, osnov
    for ime, v in FAM[fam]["special"].items():
        if v == p: return poredjenje.SPEC_ALPHA[ime], osnov
    return poredjenje.andness(FAM[fam]["f"], p), osnov

def pretraga(fam, n, g):
    ok = (g.min_atom >= -TOL).values; al = g.alpha.values
    if ok.all(): return al.max()
    if not ok[0]: return np.nan
    k = np.argmin(ok)            # prva nedopustiva
    lo, hi = al[k - 1], al[k]
    for _ in range(8):
        m = (lo + hi) / 2
        v, _, _ = najmanji_atom(operator(fam, m)[0], n, np.random.default_rng(12345 + n), N=20000 if n < 6 else 8000)
        if v >= -TOL: lo = m
        else: hi = m
    return (lo + hi) / 2

def posao(arg):
    fam, n, g = arg
    poredjenje.postavi_mrezu(1000); a, osnov = tacna(fam, n)
    poredjenje.postavi_mrezu(400)          # brza kvadratura za polovljenje (tacnost alpha oko 1e-6)
    return dict(operator=fam, n=n, alpha_prag=a, osnov=osnov, alpha_pretraga=pretraga(fam, n, g))

if __name__ == "__main__":
    D = pd.read_csv(os.path.join(OVDE, "rez_eksperiment1.csv"))
    jobs = [(f, n, D[(D.operator == f) & (D.n == n)].dropna(subset=["min_atom"]).sort_values("alpha"))
            for f in D.operator.unique() for n in NS]
    with Pool(4) as P:
        df = pd.DataFrame(P.map(posao, jobs, chunksize=1))
    df.to_csv(os.path.join(OVDE, "rez_pragovi.csv"), index=False)
    print(df.to_string())
