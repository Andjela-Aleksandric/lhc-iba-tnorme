"""Stabilnost Wine rezultata: isti postupak za parove i trojke na vise stratifikovanih podela.

Podele dele ista vina, pa ponavljanja nisu nezavisna i ne daju statisticki test.

Pokretanje iz korena repozitorijuma:  python -m experiments.wine.podele [broj_podela]
"""
import sys
from pathlib import Path
from itertools import combinations
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from experiments.wine import run as W
from experiments.wine.trojke import podela, trojke

def parovi(seme):
    tr, te = podela(seme); red = []
    for i, j in combinations(range(13), 2):
        x, y, h, k, _, _ = W.thresholds(tr, te, i, j); t = k / len(te)
        r = spearmanr(tr[:, i], tr[:, j]).statistic; g = "poz" if r >= 0 else "neg"
        m = {"proizvod": x * y}
        if r >= 0: m["LHC_kor"] = W.lhc(x, y, 1 - r)
        for ime, op, b in (("Frank", W.frank_log, (-64, 0) if r >= 0 else (0, 64)), ("SS", W.schweizer_sklar, (-64, 0) if r >= 0 else (0, 1))):
            m[ime + "_kor"] = op(x, y, W.rank_parameter(op, r, b))
            m[ime + "_ucenje"] = op(x, y, W.best_parameter(op, x, y, h, b))
        red += [(g, q, 100 * np.mean(np.abs(p - t))) for q, p in m.items()]
    return pd.DataFrame(red, columns=["g", "m", "mae"]).groupby(["g", "m"]).mae.mean()

def posao(s): return parovi(s), trojke(s)

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    with Pool() as P: r = P.map(posao, range(N), chunksize=1)
    p = pd.concat([a for a, _ in r], axis=1).T; t = pd.concat([b for _, b in r], axis=1).T
    sve = []
    for ime, d in (("parovi poz", p["poz"]), ("parovi neg", p["neg"]), ("trojke", t)):
        o = pd.DataFrame({"srednji MAE": d.mean(), "sd": d.std(), "bolji od proizvoda (% podela)": 100 * d.lt(d["proizvod"], axis=0).mean(),
                          "najmanji MAE (% podela)": 100 * d.idxmin(axis=1).value_counts(normalize=True).reindex(d.columns).fillna(0)})
        print(f"\n{ime}, {N} podela\n", o.round(2).to_string())
        sve.append(o.rename_axis("model").reset_index().assign(grupa=ime, podela=N))
    pd.concat(sve).to_csv(Path(__file__).resolve().parent / "podele.csv", index=False, float_format="%.6f")
