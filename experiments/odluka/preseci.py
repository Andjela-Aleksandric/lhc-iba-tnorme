"""Preseci sa 2 do 20 atributa: koliko modeli grese kada je atributa vise od deset.

Skupovi: Loans (20 atributa zahteva za kredit), Breast Cancer (30) i WineQuality (11).
Dogadjaj je x_i <= kvantil, a nivo kvantila se za svaki atribut slucajno bira iz {0,50, 0,75, 0,90}, da
preseci sa mnogo atributa ne bi bili prazni. Za svako n: 40 slucajnih podskupova, po 10 izbora nivoa.
Loans i WineQuality: 10 delova bez zajednickih redova, svaki 70/30. Breast Cancer: 20 podela 70/30.
Rezultat je MAE u procentnim poenima i relativna greska 100 * suma|procena - stvarno| / suma stvarno.
Pokretanje iz korena repozitorijuma:  python -m experiments.odluka.preseci
"""
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr
from sklearn.datasets import load_breast_cancer
from sklearn.model_selection import train_test_split

from experiments.odluka.modeli import JEDNA, presek, uzorak
from experiments.odluka.podaci import krediti
from experiments.parovi.run import delovi, veliki

OUT = Path(__file__).resolve().parent
NIVOI = np.array([0.50, 0.75, 0.90])
NS = {"Loans": (2, 3, 5, 10, 15, 20), "Breast Cancer": (2, 3, 5, 10, 15, 20), "WineQuality": (2, 3, 5, 10)}
PONAVLJANJA = {"Loans": 10, "Breast Cancer": 20, "WineQuality": 10}
SKUPOVA, IZBORA = 40, 10


def podela(ime, r):
    if ime == "Breast Cancer":
        X, y = load_breast_cancer(return_X_y=True)
        return train_test_split(X, test_size=0.3, random_state=r, stratify=y)
    X = krediti()[0] if ime == "Loans" else veliki()["WineQuality"]
    D = X[delovi(X)[r]]
    m = int(round(0.7 * len(D)))
    return D[:m], D[m:]


def posao(arg):
    ime, r = arg
    tr, te = podela(ime, r)
    q = np.quantile(tr, NIVOI, axis=0).T                       # [atribut, nivo]
    A, B = tr[:, :, None] <= q[None], te[:, :, None] <= q[None]
    m, R = A.mean(0), spearmanr(tr).statistic
    out = []
    for n in NS[ime]:
        rng = np.random.default_rng([2026, n])
        for s in range(SKUPOVA):
            S = np.sort(rng.choice(tr.shape[1], n, replace=False))
            L = rng.integers(0, 3, (IZBORA, n))
            Rs = R[np.ix_(S, S)]
            p = np.array([m[S, l] for l in L]).T               # (n, IZBORA)
            stvarno = np.array([B[:, S, l].all(1).mean() for l in L])
            v = {"ucestalost": np.array([A[:, S, l].all(1).mean() for l in L])}
            for mod in JEDNA:
                v[mod] = presek(mod, p, Rs)(tuple(range(n)))
            Z = uzorak(Rs)
            v["Gaus"] = np.array([(Z <= norm.ppf(t)).all(1).mean() for t in p.T])
            for mod, x in v.items():
                out.append((ime, r, n, mod, 100 * np.abs(x - stvarno).sum(), 100 * stvarno.sum(), IZBORA))
    d = pd.DataFrame(out, columns=["skup", "deo", "n", "model", "greska", "stvarno", "broj"])
    g = d.groupby(["skup", "deo", "n", "model"])[["greska", "stvarno", "broj"]].sum()
    g["mae"] = g.greska / g.broj
    g["relativna_%"] = 100 * g.greska / g.stvarno
    g["srednji_presek_%"] = g.stvarno / g.broj
    return g.drop(columns=["greska", "stvarno", "broj"]).reset_index()


if __name__ == "__main__":
    with Pool() as pool:
        d = pd.concat(pool.map(posao, [(i, r) for i, k in PONAVLJANJA.items() for r in range(k)], chunksize=1))
    d.to_csv(OUT / "preseci_po_delu.csv", index=False, float_format="%.6g")
    s = d.pivot_table(index=["skup", "n", "deo"], columns="model", values="mae")
    z = d.groupby(["skup", "n", "model"])[["mae", "relativna_%", "srednji_presek_%"]].mean().reset_index()
    b = pd.DataFrame({m: (s["Gaus"] < s[m]).groupby(["skup", "n"]).sum() for m in s.columns if m != "Gaus"})
    z["Gaus_bolji_u"] = [np.nan if m == "Gaus" else b.loc[(k, n), m] for k, n, m in zip(z.skup, z.n, z.model)]
    z["ponavljanja"] = z.skup.map(PONAVLJANJA)
    z.to_csv(OUT / "preseci.csv", index=False, float_format="%.4f")
    print(z.pivot_table(index=["skup", "n"], columns="model", values="mae").round(2).to_string())
    print(z.pivot_table(index=["skup", "n"], columns="model", values="relativna_%").round(1).to_string())
