"""Eksperiment 2: negativni atomi zamenjeni nulom.

Varijanta A (odsecanje):        a'_S = max(a_S, 0)                   (zbir atoma = 1 + N)
Varijanta B (odsecanje + norm.): a''_S = max(a_S, 0) / (1 + N)       (zbir atoma = 1)
N(x) = sum_S max(-a_S, 0) je negativna masa.

Za svaku tacku racunaju se:
  - N(x)
  - najveca greska vrednosti logickog izraza: sup_phi |V'(phi) - V(phi)|; za A to je N(x),
    za B to je sum_S max(a''_S - a_S, 0)
  - greska vrednosti primarnih atributa: max_i |V'(A_i) - x_i|
  - greska preseka: max_{S != prazan} |T'_S - T_S|, gde je T'_S = sum_{K sup S} a'_K
  - V'(tautologija) - 1 (samo A)
Izlaz: rez_eksperiment2.csv u ovoj fascikli.
"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from zajednicko import *
import pandas as pd
from multiprocessing import Pool

ALPHE = np.round(np.linspace(1.0, 1.5, 21), 4)
OPER = ["osnova"] + list(FAM)
NS = (2, 3, 4, 5, 6)
NPTS = {2: 200_000, 3: 100_000, 4: 100_000, 5: 50_000, 6: 25_000}

def preseci_iz_atoma(A, n):
    """T_S = zbir atoma po nadskupovima (Mobijusova inverzija unazad)."""
    T = A.copy()
    for i in range(n):
        b = 1 << i
        for m in range(2 ** n):
            if not m & b:
                T[m] += T[m | b]
    return T

def mere(A, X):
    n = X.shape[0]
    neg = np.maximum(-A, 0).sum(0)
    Ap = np.maximum(A, 0)
    App = Ap / Ap.sum(0)
    T0 = preseci_iz_atoma(A, n)
    out = {}
    for ime, B in (("A", Ap), ("B", App)):
        D = B - A
        izraz = np.maximum(D, 0).sum(0) if ime == "B" else neg
        TB = preseci_iz_atoma(B, n)
        jedan = [(1 << i) for i in range(n)]
        marg = np.abs(TB[jedan] - X).max(0)
        pres = np.abs(TB[1:] - T0[1:]).max(0)
        out[ime] = dict(izraz=izraz, marg=marg, pres=pres)
    return neg, out

def posao(arg):
    fam, a = arg
    Tn, p = operator(fam, a)
    rows = []
    if Tn is None:
        return rows
    for n in NS:
        rng = np.random.default_rng(7 * n + int(a * 1000))
        X = rng.random((n, NPTS[n]))
        A = atoms(Tn, X)
        neg, o = mere(A, X)
        ima = neg > TOL
        r = dict(operator=fam, alpha=a, parametar=p, n=n,
                 udeo_neg=float(ima.mean()), N_sr=float(neg.mean()), N_max=float(neg.max()),
                 N_sr_uslovno=float(neg[ima].mean()) if ima.any() else 0.0)
        for v in ("A", "B"):
            for k in ("izraz", "marg", "pres"):
                r[f"{v}_{k}_sr"] = float(o[v][k].mean())
                r[f"{v}_{k}_max"] = float(o[v][k].max())
        rows.append(r)
    print(fam, a, [round(r["N_sr"], 5) for r in rows], flush=True)
    return rows

if __name__ == "__main__":
    jobs = [(f, a) for f in OPER for a in ALPHE]
    with Pool(4) as P:
        res = P.map(posao, jobs, chunksize=1)
    df = pd.DataFrame([r for rr in res for r in rr])
    df.to_csv(os.path.join(os.path.dirname(__file__), "rez_eksperiment2.csv"), index=False)
