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
# Symmetry-adapted triangle quadrature avoids integrating across the diagonal kink
# of the comonotone/min copula.
nod, w = np.polynomial.legendre.leggauss(64)
unit_nodes = (nod + 1) / 2
unit_weights = w / 2
U, S_GRID = np.meshgrid(unit_nodes, unit_nodes, indexing="ij")
V = U + (1.0-U)*S_GRID
AREA = 2.0 * np.outer(unit_weights, unit_weights) * (1.0-U)
F = lambda x, y, z: frank(x, y, np.exp(z))
S = schweizer_sklar

def lhc2(u, v, l): return (1 - l) * np.minimum(u, v) + l * u * v
def rho(op, z): return 12 * np.sum(AREA * op(U, V, z)) - 3

def uci(loss, lo, hi, grid_size=513):
    """Grid-assisted one-dimensional minimization; avoids a unimodality assumption."""
    lo, hi = float(lo), float(hi)
    if not lo < hi:
        raise ValueError("Parameter bounds must satisfy lo < hi.")
    grid = np.unique(np.concatenate([
        np.linspace(lo, hi, int(grid_size)),
        np.linspace(max(lo, -4.0), min(hi, 4.0), 129),
        np.array([lo, hi, 0.0]),
    ]))
    grid = grid[(grid >= lo) & (grid <= hi)]
    values = np.asarray([loss(float(z)) for z in grid], dtype=float)
    if not np.isfinite(values).any():
        raise RuntimeError("Loss is non-finite throughout the parameter interval.")

    best_index = int(np.nanargmin(values))
    candidates = [(float(values[best_index]), float(grid[best_index]))]
    if np.nanmax(values) - np.nanmin(values) <= 1e-14:
        return float(grid[best_index])

    minima = [i for i in range(1, len(grid)-1)
              if np.isfinite(values[i])
              and values[i] <= values[i-1] and values[i] <= values[i+1]
              and (values[i] < values[i-1] or values[i] < values[i+1])]
    for i in minima:
        result = minimize_scalar(
            loss, bounds=(float(grid[i-1]), float(grid[i+1])),
            method="bounded", options={"xatol": 1e-10}
        )
        if result.success and np.isfinite(result.fun):
            candidates.append((float(result.fun), float(result.x)))
    return min(candidates, key=lambda item: (item[0], item[1]))[1]


def iz_korelacije(op, cilj, lo, hi):
    """Return parameter and saturation status for a target Spearman coefficient.

    The monotonicity needed by brentq is checked on a diagnostic grid.
    A target outside the admissible family subrange is clipped to the closest
    endpoint and explicitly labelled as saturated.
    """
    grid = np.linspace(float(lo), float(hi), 65)
    values = np.asarray([rho(op, z) for z in grid], dtype=float)
    if not np.isfinite(values).all() or not np.isfinite(cilj):
        raise ValueError("Spearman calibration received non-finite values.")
    if np.any(np.diff(values) > 1e-8):
        raise ValueError("Spearman coefficient is not non-increasing on calibration grid.")
    a, b = float(values[0]), float(values[-1])
    if cilj >= a:
        return float(lo), "gornja_korelaciona_granica"
    if cilj <= b:
        return float(hi), "donja_korelaciona_granica"
    z = brentq(lambda z: rho(op, z) - cilj, lo, hi, xtol=1e-11, rtol=1e-11)
    return float(z), "unutrasnje"

def podela(seme):
    d = load_wine()
    return train_test_split(d.data, test_size=0.3, random_state=seme, stratify=d.target)

FEATURE_NAMES = tuple(load_wine().feature_names)


def trojke(seme, return_details=False):
    tr, te = podela(seme)
    Q = np.quantile(tr, (0.25, 0.50, 0.75), axis=0)
    Atr = tr[:, :, None] <= Q.T[None]
    Ate = te[:, :, None] <= Q.T[None]
    K_s = spearmanr(tr).statistic
    red = []
    detalji = []

    for i, j, k in combinations(range(13), 3):
        K = list(product(range(3), repeat=3))
        a, b, c = (np.array([Atr[:, q, t[m]] for t in K])
                   for m, q in enumerate((i, j, k)))
        ta, tb, tc = (np.array([Ate[:, q, t[m]] for t in K])
                      for m, q in enumerate((i, j, k)))
        u, v, wq = a.mean(axis=1), b.mean(axis=1), c.mean(axis=1)
        cilj = (a & b & c).mean(axis=1)
        test_intersection = (ta & tb & tc).mean(axis=1)
        rs = float(np.mean([K_s[i, j], K_s[i, k], K_s[j, k]]))

        def iterated(op, z):
            return op(op(u, v, z), wq, z)

        def direct_lhc(lam):
            return (1-lam) * np.minimum(np.minimum(u, v), wq) + lam*u*v*wq

        raw_lam = 1.0 - rs
        lam_corr = float(np.clip(raw_lam, 0.0, 1.0))
        lam_status = ("donja_granica" if raw_lam < 0 else
                      "gornja_granica" if raw_lam > 1 else "unutrasnje")
        lam_fit = uci(lambda z: np.mean((direct_lhc(z)-cilj)**2), 0.0, 1.0)

        models = {
            "ucestalost": cilj,
            "proizvod": u*v*wq,
            "minimum": np.minimum(np.minimum(u, v), wq),
            "LHC_kor": direct_lhc(lam_corr),
            "LHC_trojke": direct_lhc(lam_fit),
        }
        parameters = {
            "rho_mean": rs,
            "LHC_lambda_corr": lam_corr,
            "LHC_lambda_corr_status": lam_status,
            "LHC_lambda_fit": lam_fit,
        }

        for name, op, hi in (("Frank", F, L2), ("SS", S, 0.5)):
            lo = -64.0
            z_corr, corr_status = iz_korelacije(op, rs, lo, hi)
            z_fit = uci(lambda z: np.mean((iterated(op, z)-cilj)**2), lo, hi)
            models[name + "_kor"] = iterated(op, z_corr)
            models[name + "_trojke"] = iterated(op, z_fit)
            parameters[name + "_calibration_coordinate_corr"] = z_corr
            parameters[name + "_corr_status"] = corr_status
            parameters[name + "_calibration_coordinate_fit"] = z_fit
            if name == "Frank":
                parameters[name + "_s_corr"] = float(np.exp(z_corr))
                parameters[name + "_s_fit"] = float(np.exp(z_fit))
            else:
                parameters[name + "_p_corr"] = float(z_corr)
                parameters[name + "_p_fit"] = float(z_fit)

        errors = {name: float(100*np.mean(np.abs(pred-test_intersection)))
                  for name, pred in models.items()}
        red.append(errors)
        detail = {
            "seed": int(seme),
            "feature_1": FEATURE_NAMES[i],
            "feature_2": FEATURE_NAMES[j],
            "feature_3": FEATURE_NAMES[k],
            "rho_mean_pairwise": rs,
            **parameters,
            **{f"mae_pp_{name}": value for name, value in errors.items()},
        }
        detalji.append(detail)

    result = pd.DataFrame(red).mean()
    details = pd.DataFrame(detalji)
    return (result, details) if return_details else result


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
    t, details = trojke(2026, return_details=True)
    print("\nTrojke, seme 2026\n", t.round(3).to_string())
    OUT = Path(__file__).resolve().parent
    c.rename_axis("model").rename("mae").to_csv(OUT / "cena_dopustivosti.csv", float_format="%.8f")
    t.rename_axis("model").rename("mae").to_csv(OUT / "trojke.csv", float_format="%.8f")
    details.to_csv(OUT / "trojke_detaljno_seed2026.csv", index=False, float_format="%.10g")
