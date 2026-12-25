"""Zasebna korelacija za svaki par naspram jedne srednje korelacije, za preseke 2 do 5 atributa.

Skupovi:
  mali    Wine, Breast Cancer, Diabetes, Iris: 40 podela 70/30, podele se preklapaju (opisno).
  veliki  Diamonds, Housing, WineQuality: skup se slucajno podeli na 10 delova bez zajednickih redova.
          Svaki deo ima svojih 70 % za obuku i 30 % za proveru, pa nijedan red nije u dva dela.
Pragovi, marginale i korelacije racunaju se samo na obuci. Najvise 60 slucajnih podskupova atributa po n.

Modeli (nijedan se ne uci na presecima):
  proizvod
  linearni     jedna srednja korelacija; za negativnu i n >= 3 to je proizvod
  Frank, SS    jedna srednja korelacija, parametar ogranicen tacnom granicom za n
  blok         zasebna korelacija za svaki par (blokovi.py)
  Gaus         zasebna korelacija za svaki par, Gausova kopula sa r = 2 sin(pi rho / 6); i ona je n-kopula,
               pa ima nenegativne atome, ali nema zatvoren oblik (racuna se na 16384 Sobolove tacke)
  ucestalost   presek izmeren na obuci

Veliki skupovi se citaju iz foldera podaci/ (preuzima ih preuzmi.py).
Pokretanje iz korena repozitorijuma:  python -m experiments.parovi.run
"""
import sys
from functools import lru_cache
from itertools import combinations, product
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, qmc, spearmanr, t as student

from blokovi import blok_model, tezine
from experiments.skupovi.run import KVANTILI, OPERATORI, iz_rho, linearni, podela, ucitaj
from granice import parametar

OUT = Path(__file__).resolve().parent
PODACI = OUT / "podaci"
DELOVA, PODELA, MAX_SKUPOVA = 10, 40, 60
MODELI = ["proizvod", "linearni", "Frank", "SS", "blok", "Gaus", "ucestalost"]


def veliki():
    d = pd.read_csv(PODACI / "diamonds.csv").drop_duplicates()
    h = pd.read_csv(PODACI / "housing.csv").drop_duplicates()
    q = pd.concat([pd.read_csv(PODACI / f"winequality-{b}.csv", sep=";") for b in ("red", "white")])
    q = q.drop(columns="quality").drop_duplicates()
    return {"Diamonds": d.select_dtypes("number").dropna().to_numpy(float),
            "Housing": h.select_dtypes("number").dropna().to_numpy(float),
            "WineQuality": q.to_numpy(float)}


def delovi(X, broj=DELOVA):
    """Slucajna podela redova na delove bez zajednickih redova."""
    return np.array_split(np.random.default_rng(2026).permutation(len(X)), broj)


def gornja(fam, n):
    """Najveca dopustiva vrednost z = ln s (Frank), odnosno p (SS)."""
    if fam == "Frank":
        return np.inf if n == 2 else float(np.log(float(parametar("Frank", n)[0])))
    return 1.0 / (n - 1)


@lru_cache(None)
def sobol(n):
    return norm.ppf(qmc.Sobol(n, seed=2026).random_base2(14))


def gausova(rho, x):
    """P(U_1 <= x_1, ..., U_n <= x_n) za Gausovu kopulu sa zadatim Spirmanovim koeficijentima; x je (n, N)."""
    n = len(x)
    S = np.eye(n)
    for (i, j), r in zip(combinations(range(n), 2), 2 * np.sin(np.pi * np.asarray(rho) / 6)):
        S[i, j] = S[j, i] = r
    e, Q = np.linalg.eigh(S)
    L = Q * np.sqrt(np.maximum(e, 1e-12))              # ako S nije pozitivno poludefinitna, najbliza takva
    L /= np.sqrt((L ** 2).sum(1))[:, None]
    Z = sobol(n) @ L.T
    prag = norm.ppf(np.clip(x, 0.0, 1.0))
    return np.array([np.logical_and.reduce([Z[:, j] <= p[j] for j in range(n)]).mean() for p in prag.T])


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
    m = A.mean(0)
    rows = []
    for n in range(2, min(5, k) + 1):
        skupovi = list(combinations(range(k), n))
        if len(skupovi) > MAX_SKUPOVA:
            izbor = np.random.default_rng(2026 + n).choice(len(skupovi), MAX_SKUPOVA, replace=False)
            skupovi = [skupovi[i] for i in sorted(izbor)]
        K = list(product(range(3), repeat=n))
        for skup in skupovi:
            x = np.array([[m[a, t[j]] for t in K] for j, a in enumerate(skup)])
            Fa, Fb = (np.array([np.logical_and.reduce([Z[:, a, t[j]] for j, a in enumerate(skup)]).mean()
                                for t in K]) for Z in (A, B))
            rho = np.array([R[a, b] for a, b in combinations(skup, 2)])
            sr = float(rho.mean())
            w, ostvareno = tezine(rho)
            v = {"proizvod": np.prod(x, axis=0), "linearni": linearni(sr, *x), "ucestalost": Fa,
                 "blok": blok_model(x, w), "Gaus": gausova(rho, x)}
            for fam, (op, _, _) in OPERATORI.items():
                z = iz_rho(fam, sr, gornja(fam, n))
                s = x[0]
                for b in x[1:]:
                    s = op(s, b, z)
                v[fam] = s
            rows.append({"skup": ime, "deo": r, "n": n, "znak": "rho >= 0" if sr >= 0 else "rho < 0",
                         "dostizna": float(np.max(np.abs(ostvareno - rho)) < 1e-6),
                         "odstupanje_R": np.max(np.abs(ostvareno - rho)),
                         **{a: 100 * np.abs(b - Fb).mean() for a, b in v.items()}})
    d = pd.DataFrame(rows)
    d["podskupova"] = 1
    g = d.groupby(["skup", "deo", "n", "znak"])
    s = g[MODELI + ["dostizna", "odstupanje_R"]].mean()
    s["podskupova"] = g.podskupova.sum()
    # svi podskupovi zajedno
    g = d.groupby(["skup", "deo", "n"])
    u = g[MODELI + ["dostizna", "odstupanje_R"]].mean()
    u["podskupova"] = g.podskupova.sum()
    return pd.concat([s.reset_index(), u.reset_index().assign(znak="svi")])


def zbirno(d):
    out = []
    for (ime, n, znak), g in d.groupby(["skup", "n", "znak"]):
        red = {"skup": ime, "n": n, "znak": znak, "ponavljanja": len(g), "podskupova": g.podskupova.mean(),
               **g[MODELI].mean(), "dostizna_%": 100 * g.dostizna.mean()}
        for model in ("blok", "Gaus"):
            for prema in ("proizvod", "linearni", "Frank", "SS"):
                raz = g[prema] - g[model]
                red[f"{model}_bolji_od_{prema}"] = int((raz > 0).sum())
                if ime not in ucitaj() and len(g) == DELOVA:      # delovi nemaju zajednickih redova
                    h = student.ppf(0.975, len(g) - 1) * raz.std(ddof=1) / np.sqrt(len(g))
                    red[f"{model}_{prema}_od"], red[f"{model}_{prema}_do"] = raz.mean() - h, raz.mean() + h
        out.append(red)
    return pd.DataFrame(out)


if __name__ == "__main__":
    imena = [(s, r) for s in ucitaj() for r in range(PODELA)]
    if all((PODACI / f).exists() for f in ("diamonds.csv", "housing.csv", "winequality-red.csv")):
        imena += [(s, r) for s in ("Diamonds", "Housing", "WineQuality") for r in range(DELOVA)]
    else:
        print("Nema velikih skupova, prvo pokrenuti python -m experiments.parovi.preuzmi", file=sys.stderr)
    with Pool() as pool:
        d = pd.concat(pool.map(posao, imena, chunksize=1))
    d.to_csv(OUT / "po_delu.csv", index=False, float_format="%.6g")
    z = zbirno(d)
    z.to_csv(OUT / "zbirno.csv", index=False, float_format="%.4f")
    print(z[["skup", "n", "znak", "podskupova"] + MODELI + ["dostizna_%"]].round(2).to_string())
