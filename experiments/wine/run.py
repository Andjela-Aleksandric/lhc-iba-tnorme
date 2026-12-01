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
nodes, weights = np.polynomial.legendre.leggauss(64)
U, V = np.meshgrid((nodes + 1) / 2, (nodes + 1) / 2)
AREA = np.outer(weights, weights) / 4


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
    def residual(z):
        return 12 * np.sum(AREA * operator(U, V, z)) - 3 - target
    return brentq(residual, *bounds)


def best_parameter(operator, x, y, observed, bounds):
    def loss(z):
        return np.mean((operator(x, y, z) - observed) ** 2)
    result = minimize_scalar(loss, bounds=bounds, method="bounded")
    if not result.success:
        raise RuntimeError(result.message)
    return min([*bounds, result.x], key=loss)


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
