"""Izrazi sa atributom i njegovom negacijom: ekvivalencija i ako-onda-inace.

Dogadjaji su isti kao u experiments/parovi: atribut je ispod praga (kvantili 25, 50 i 75 % na obuci).
  ekvivalencija   (a i b) ili (ne a i ne b)           GBP: 1 - x_a - x_b + 2 T(x_a, x_b)
  ako-onda-inace  (a i b) ili (ne a i c)              GBP: T(x_a, x_b) + x_c - T(x_a, x_c)
Oba izraza koriste samo parove, pa svaki par ima svoj Spirmanov koeficijent.
Modeli: proizvod, minimum, linearni (LHC za rho >= 0, mesavina proizvoda i W za rho < 0), Frank sa istim rho,
ucestalost (izmerena na obuci, referenca). Greska: srednje apsolutno odstupanje od ucestalosti na proveri, u p.p.
Mali skupovi: 40 podela 70/30. Veliki: 10 delova bez zajednickih redova (kao u experiments/parovi).
Najvise 60 slucajnih parova i 60 slucajnih trojki po skupu.
Pokretanje iz korena repozitorijuma:  python -m experiments.izrazi.run
"""
from itertools import combinations, permutations, product
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from experiments.parovi.run import PODELA, delovi, veliki
from experiments.skupovi.run import KVANTILI, OPERATORI, iz_rho, linearni, podela, ucitaj

OUT = Path(__file__).resolve().parent
MAX = 60
MODELI = ["proizvod", "minimum", "linearni", "Frank", "ucestalost"]


def T(model, rho, x, y, A=None, a=None, b=None, ta=None, tb=None):
    if model == "proizvod":
        return x * y
    if model == "minimum":
        return np.minimum(x, y)
    if model == "linearni":
        return linearni(rho, x, y)
    op = OPERATORI["Frank"][0]
    return op(x, y, iz_rho("Frank", rho))


def posao(arg):
    ime, r = arg
    if ime in ucitaj():
        X, y = ucitaj()[ime]
        tr, A, B = podela(ime, X, y, r)
    else:
        X = veliki()[ime]
        D = X[delovi(X)[r]]
        m = int(round(0.7 * len(D)))
        tr = D[:m]
        q = np.quantile(tr, KVANTILI, axis=0).T
        A, B = tr[:, :, None] <= q[None], D[m:][:, :, None] <= q[None]
    k = X.shape[1]
    R = spearmanr(tr).statistic
    mg = A.mean(0)
    rng = np.random.default_rng(2026 + r)
    parovi = list(combinations(range(k), 2))
    if len(parovi) > MAX:
        parovi = [parovi[i] for i in sorted(rng.choice(len(parovi), MAX, replace=False))]
    trojke = list(permutations(range(k), 3))
    trojke = [trojke[i] for i in sorted(rng.choice(len(trojke), min(MAX, len(trojke)), replace=False))]
    rows = []
    for a, b in parovi:
        K = list(product(range(3), repeat=2))
        x = np.array([mg[a, t[0]] for t in K]); yv = np.array([mg[b, t[1]] for t in K])
        def F(Z):
            return np.array([(Z[:, a, t[0]] == Z[:, b, t[1]]).mean() for t in K])
        Fa, Fb = F(A), F(B)
        for mod in MODELI:
            v = Fa if mod == "ucestalost" else 1 - x - yv + 2 * T(mod, R[a, b], x, yv)
            rows.append(("ekvivalencija", mod, 100 * np.abs(v - Fb).mean()))
    for a, b, c in trojke:
        K = list(product(range(3), repeat=3))
        xa = np.array([mg[a, t[0]] for t in K]); xb = np.array([mg[b, t[1]] for t in K]); xc = np.array([mg[c, t[2]] for t in K])
        def F(Z):
            return np.array([np.where(Z[:, a, t[0]], Z[:, b, t[1]], Z[:, c, t[2]]).mean() for t in K])
        Fa, Fb = F(A), F(B)
        for mod in MODELI:
            v = Fa if mod == "ucestalost" else T(mod, R[a, b], xa, xb) + xc - T(mod, R[a, c], xa, xc)
            rows.append(("ako-onda-inace", mod, 100 * np.abs(v - Fb).mean()))
    d = pd.DataFrame(rows, columns=["izraz", "model", "mae"])
    d = d.groupby(["izraz", "model"]).mae.mean().reset_index()
    d.insert(0, "deo", r); d.insert(0, "skup", ime)
    return d


if __name__ == "__main__":
    poslovi = [(s, r) for s in ucitaj() for r in range(PODELA)] + [(s, r) for s in veliki() for r in range(10)]
    with Pool() as pool:
        d = pd.concat(pool.map(posao, poslovi, chunksize=1))
    d.to_csv(OUT / "po_delu.csv", index=False, float_format="%.6g")
    s = d.pivot_table(index=["izraz", "skup", "deo"], columns="model", values="mae")
    z = s.groupby(["izraz", "skup"]).agg(["mean", "std"])
    z.columns = [f"{m}_{f}" for m, f in z.columns]
    for mod in ("linearni", "Frank", "minimum"):
        z[f"{mod}_bolji_od_proizvoda_%"] = 100 * (s[mod] < s["proizvod"]).groupby(["izraz", "skup"]).mean()
    z.to_csv(OUT / "zbirno.csv", float_format="%.4f")
    print(z[[c for c in z.columns if c.endswith("mean") or c.endswith("%")]].round(2).to_string())
