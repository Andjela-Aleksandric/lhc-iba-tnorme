"""Numericki pragovi uz dozvoljenu negativnu masu N <= 0.05.

prag_sr procenjuje prag za SREDNJU negativnu masu na uzorku.
prag_max je heuristicka lokalna pretraga i nije sertifikovana gornja granica
supremuma negativne mase.
"""
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from zajednicko import *
import pandas as pd
from multiprocessing import Pool
from scipy.optimize import minimize
import poredjenje

OVDE = os.path.dirname(os.path.abspath(__file__))
GRESKA = 0.05
ALPHA_MIN = {"Hamacher": 1.1306, "Sugeno-Weber": 1.25}

def tacke_masa(n):
    d = np.tile(np.linspace(0.002, 0.998, 499), (n, 1))
    v = np.linspace(0.02, 0.98, 33)
    A, B = (z.ravel() for z in np.meshgrid(v, v))
    dva = [np.vstack([np.tile(A, (k, 1)), np.tile(B, (n-k, 1))]) for k in range(1, n)]
    return np.concatenate([d, *dva, np.random.default_rng(n).random((n, 4000))], axis=1)

def masa(T, X):
    return np.maximum(-atoms(T, X), 0).sum(0)

def najveca_masa(T, n, X):
    """Najbolja pronadjena vrednost; nije sertifikovani globalni maksimum."""
    values = masa(T, X)
    best = float(values.max())
    for k in np.argsort(-values)[:9:4]:
        result = minimize(
            lambda z: -float(masa(T, np.clip(z, 0, 1).reshape(n, 1))[0]),
            X[:, k], method="Nelder-Mead",
            options=dict(maxiter=250*n, xatol=1e-7, fatol=1e-9))
        best = max(best, float(-result.fun))
    return best

def prag_max(arg):
    """Heuristicki prag za pronadjeni maksimum negativne mase.

    Najpre proverava grub alpha-grid. Bisection se koristi samo ako su vrednosti
    pronadjene na tom gridu monotono neopadajuce. U suprotnom se vraca prvi
    detektovani interval bez tvrdnje o globalnom pragu.
    """
    fam, n = arg
    poredjenje.postavi_mrezu(400)
    if n == 2 and fam not in ("Aczel-Alsina", "Dombi", "Hamacher"):
        return fam, n, 1.5, "n2_poseban_slucaj", True

    X = tacke_masa(n)
    lo, hi = ALPHA_MIN.get(fam, 1.0), 1.4999
    alpha_grid = np.linspace(lo, hi, 9)
    mass_grid = []
    for alpha in alpha_grid:
        Tn, _ = operator(fam, float(alpha))
        mass_grid.append(0.0 if Tn is None else najveca_masa(Tn, n, X))
    mass_grid = np.asarray(mass_grid, dtype=float)
    monotonic = bool(np.all(np.diff(mass_grid) >= -1e-8))
    above = np.flatnonzero(mass_grid > GRESKA)

    if len(above) == 0:
        return fam, n, float(alpha_grid[-1]), "nije_dostignut_na_mrezi", monotonic
    k = int(above[0])
    if k == 0:
        return fam, n, float(alpha_grid[0]), "ispod_opsega", monotonic
    if not monotonic:
        return fam, n, float(alpha_grid[k-1]), "nemonoton_prvi_prelaz_na_mrezi", False

    lo, hi = float(alpha_grid[k-1]), float(alpha_grid[k])
    for _ in range(14):
        mid = (lo + hi) / 2
        Tn, _ = operator(fam, mid)
        value = 0.0 if Tn is None else najveca_masa(Tn, n, X)
        if value <= GRESKA:
            lo = mid
        else:
            hi = mid
    return fam, n, (lo + hi) / 2, "interpolisan_prvi_prelaz_uz_monotonost_na_mrezi", True
def prag_sr(g):
    """Interpolisani prvi prag srednje negativne mase na alpha-mrezi.

    Vraća (alpha, status). Status razlikuje prag ispod opsega, prvi prelaz
    i slucaj kada prag nije dostignut. Ne pretpostavlja monotonost.
    """
    g = g.sort_values("alpha")
    a = np.asarray(g.alpha, dtype=float)
    y = np.asarray(g.N_sr, dtype=float)
    if len(a) == 0:
        raise ValueError("Grupa nema nijednu tacku.")
    if not np.all(np.isfinite(a)) or not np.all(np.isfinite(y)):
        raise ValueError("alpha i N_sr moraju biti konacne vrednosti.")
    if np.any(np.diff(a) <= 0):
        raise ValueError("alpha mora biti strogo rastuca.")
    above = np.flatnonzero(y > GRESKA)
    if len(above) == 0:
        return float(a[-1]), "nije_dostignut"
    k = int(above[0])
    if k == 0:
        return float(a[0]), "ispod_opsega"
    if y[k] == y[k-1]:
        return float(a[k]), "diskretan_prelaz"
    estimate = a[k-1] + (GRESKA-y[k-1])*(a[k]-a[k-1])/(y[k]-y[k-1])
    return float(estimate), "interpolisan_prvi_prelaz"

if __name__ == "__main__":
    E2 = pd.read_csv(os.path.join(OVDE, "rez_eksperiment2.csv"))
    summaries = []
    for (fam, n), group in E2.groupby(["operator", "n"]):
        estimate, status = prag_sr(group)
        y = group.sort_values("alpha").N_sr.to_numpy()
        summaries.append(dict(operator=fam, n=n, alpha_prag_sr=estimate, status=status,
            monotonic_non_decreasing=bool(np.all(np.diff(y) >= -1e-12)), observed_points=len(y)))
    sr = pd.DataFrame(summaries)
    jobs = [(fam, n) for n in (6, 5, 4, 3, 2) for fam in ["osnova"] + list(FAM)]
    with Pool(4) as pool:
        mx = pd.DataFrame(pool.map(prag_max, jobs, chunksize=1),
            columns=["operator", "n", "alpha_prag_max", "status", "monotono_na_mrezi"])
    sr.to_csv(os.path.join(OVDE, "rez_prag5_sr.csv"), index=False, float_format="%.8f")
    mx.to_csv(os.path.join(OVDE, "rez_prag5_max.csv"), index=False, float_format="%.8f")
    print(sr.to_string(index=False))
    print(mx.to_string(index=False))
