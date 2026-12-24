"""Run from repository root: python -m experiments.wine.run"""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import spearmanr
from sklearn.datasets import load_wine
from sklearn.model_selection import train_test_split
from tnorme import frank, lhc, schweizer_sklar

OUT = Path(__file__).resolve().parent
LEVELS = (0.25, 0.50, 0.75)
# Symmetry reduces the square integral to twice the triangle 0 <= u <= v <= 1.
# The map v = u + (1-u)s removes the min-copula kink from the integration interior.
nodes, weights = np.polynomial.legendre.leggauss(64)
unit_nodes = (nodes + 1) / 2
unit_weights = weights / 2
U, S = np.meshgrid(unit_nodes, unit_nodes, indexing="ij")
V = U + (1.0-U)*S
AREA = 2.0 * np.outer(unit_weights, unit_weights) * (1.0-U)


def thresholds(train, test, i, j):
    # Each event means "measurement at or below the training cutoff".
    cut_i = np.quantile(train[:, i], LEVELS)
    cut_j = np.quantile(train[:, j], LEVELS)
    a, b = np.meshgrid(cut_i, cut_j)
    def flags(data):
        return data[:, [i]] <= a.ravel(), data[:, [j]] <= b.ravel()
    ai, bj = flags(train)
    at, bt = flags(test)
    return (ai.mean(0), bj.mean(0), (ai & bj).mean(0),
            (at & bt).sum(0), a.ravel(), b.ravel())


def rank_parameter(operator, target, bounds):
    """Calibrate to Spearman rho after checking range and sampled monotonicity."""
    lo, hi = map(float, bounds)
    if not lo < hi or not np.isfinite([lo, hi, target]).all():
        raise ValueError("Invalid parameter interval or Spearman target.")

    def rho_at(z):
        return float(12 * np.sum(AREA * operator(U, V, z)) - 3)

    grid = np.linspace(lo, hi, 65)
    rho_grid = np.asarray([rho_at(z) for z in grid], dtype=float)
    if not np.all(np.isfinite(rho_grid)):
        raise ValueError("Non-finite value in Spearman calibration grid.")
    if np.any(np.diff(rho_grid) > 1e-8):
        raise ValueError("Spearman coefficient is not non-increasing on calibration grid.")

    rho_lo, rho_hi = float(rho_grid[0]), float(rho_grid[-1])
    tol = 1e-10
    if abs(rho_lo-target) <= tol:
        return lo
    if abs(rho_hi-target) <= tol:
        return hi
    if target > rho_lo + tol or target < rho_hi - tol:
        raise ValueError(
            f"Target Spearman rho={target:.8g} is outside the calibrated range "
            f"[{min(rho_lo, rho_hi):.8g}, {max(rho_lo, rho_hi):.8g}]."
        )
    return brentq(lambda z: rho_at(z)-target, lo, hi, xtol=1e-11, rtol=1e-11)


def best_parameter(operator, x, y, observed, bounds, grid_size=513):
    """Grid-assisted bounded optimization; does not assume a unimodal loss."""
    lo, hi = map(float, bounds)
    if not lo < hi:
        raise ValueError("Parameter bounds must satisfy lo < hi.")
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    observed = np.asarray(observed, dtype=float)
    if x.shape != y.shape or x.shape != observed.shape:
        raise ValueError("x, y and observed must have identical shapes.")

    def loss(z):
        prediction = np.asarray(operator(x, y, z), dtype=float)
        if prediction.shape != observed.shape or not np.all(np.isfinite(prediction)):
            return np.inf
        value = float(np.mean((prediction - observed) ** 2))
        return value if np.isfinite(value) else np.inf

    grid = np.unique(np.concatenate([
        np.linspace(lo, hi, int(grid_size)),
        np.linspace(max(lo, -4.0), min(hi, 4.0), 129),
        np.asarray([lo, hi, 0.0]),
    ]))
    grid = grid[(grid >= lo) & (grid <= hi)]
    values = np.asarray([loss(z) for z in grid])
    if not np.isfinite(values).any():
        raise RuntimeError("Loss is non-finite over the entire parameter grid.")

    if np.max(values) - np.min(values) <= 1e-14:
        return float(grid[int(np.argmin(values))])

    candidates = [(float(values[0]), lo), (float(values[-1]), hi)]
    local_minima = [i for i in range(1, len(grid)-1)
                    if values[i] <= values[i-1] and values[i] <= values[i+1]
                    and (values[i] < values[i-1] or values[i] < values[i+1])]
    for i in local_minima:
        result = minimize_scalar(
            loss, bounds=(float(grid[i-1]), float(grid[i+1])),
            method="bounded", options={"xatol": 1e-10}
        )
        if result.success and np.isfinite(result.fun):
            candidates.append((float(result.fun), float(result.x)))
        candidates.append((float(values[i]), float(grid[i])))
    return min(candidates, key=lambda item: (item[0], item[1]))[1]


def frank_log(x, y, z):
    return frank(x, y, np.exp(z))


def run():
    data = load_wine()
    train_idx, test_idx = train_test_split(np.arange(len(data.data)), test_size=0.3,
                                           random_state=2026, stratify=data.target)
    train, test = data.data[train_idx], data.data[test_idx]
    rows, events = [], []
    for i, j in combinations(range(train.shape[1]), 2):
        x, y, observed, counts, a, b = thresholds(train, test, i, j)
        target = counts / len(test)
        rho = spearmanr(train[:, i], train[:, j]).statistic
        group = "positive" if rho >= 0 else "negative"
        common = dict(first=data.feature_names[i], second=data.feature_names[j],
                      group=group, rho_train=rho)
        models = [("minimum", np.nan, np.minimum(x, y)),
                  ("product", np.nan, x*y)]
        if rho >= 0:
            gap = np.minimum(x, y) - x*y
            fitted = np.clip(np.dot(gap, np.minimum(x,y)-observed)/np.dot(gap,gap), 0, 1)
            for label, param in [("LHC_corr", 1-rho), ("LHC_fit", fitted)]:
                models.append((label, param, lhc(x,y,param)))
        # z = log(s) for Frank; p for SS. Keep the same sign branch for both fits.
        for name, op, bounds in [
                ("Frank", frank_log, (-64,0) if rho >= 0 else (0,64)),
                ("SS", schweizer_sklar, (-64,0) if rho >= 0 else (0,1))]:
            for method, z in [("corr", rank_parameter(op, rho, bounds)),
                              ("fit", best_parameter(op, x, y, observed, bounds))]:
                param = np.exp(z) if name == "Frank" else z
                models.append((name+"_"+method, param, op(x,y,z)))
        for k in range(len(target)):
            events.append(dict(**common, cutoff_first=a[k], cutoff_second=b[k],
                               margin_first=x[k], margin_second=y[k], h_train=observed[k],
                               count_test=counts[k], n_test=len(test)))
        for name, parameter, pred in models:
            assert np.all(np.isfinite(pred)) and np.all(pred >= np.maximum(0,x+y-1)-1e-10)
            assert np.all(pred <= np.minimum(x,y)+1e-10)
            rows.append(dict(**common, model=name, parameter=parameter,
                             mae=np.mean(np.abs(pred-target)), mse=np.mean((pred-target)**2)))
    scores = pd.DataFrame(rows)
    scores.to_csv(OUT/"pairs.csv", index=False, float_format="%.10g")
    pd.DataFrame(events).to_csv(OUT/"events.csv", index=False, float_format="%.10g")
    summary = scores.groupby(["group","model"]).agg(pairs=("mae","size"),
                                                     mae=("mae","mean"), mse=("mse","mean"))
    summary["rmse"] = np.sqrt(summary.pop("mse"))
    summary.to_csv(OUT/"summary.csv", float_format="%.8f")
    print(summary)
    lambdas = scores[scores.model.str.startswith("LHC")].pivot(
        index=["first","second"],columns="model",values="parameter")
    print("mean absolute lambda gap:", abs(lambdas.LHC_fit-lambdas.LHC_corr).mean())


if __name__ == "__main__":
    run()
