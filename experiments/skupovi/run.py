"""Isti test na cetiri javna skupa podataka: koliko dobro parametar iz korelacije pogadja preseke.

Skupovi su iz paketa scikit-learn: Wine (178 x 13), Breast Cancer (569 x 30), Diabetes (442 x 9, bez
binarnog atributa sex) i Iris (150 x 4). Za svaki seme deli se 70/30; pragovi (kvantili 25, 50 i 75 %),
marginalne ucestalosti i Spirmanov koeficijent racunaju se samo na delu za obuku. Greska je srednje
apsolutno odstupanje od ucestalosti preseka na delu za proveru, u procentnim poenima.

Modeli za parove (parametar je iz rho, nista se ne uci na presecima):
  proizvod     P
  linearni     (1-rho) P + rho M  za rho >= 0,  (1-|rho|) P + |rho| W  za rho < 0
  Frank, SS    clan sa istim Spirmanovim koeficijentom
  ucestalost   presek izmeren na delu za obuku (donja referenca greske)
Modeli za trojke koriste srednju korelaciju tri para. Ako je ona negativna, linearni model je proizvod,
a Frank i SS ostaju unutar tacne granice za n = 3. Na skupu Breast Cancer uzima se 286 slucajnih trojki
(seme 2026), onoliko koliko ih ima Wine.

Podele istog skupa se preklapaju, pa se rezultati tumace opisno.
Pokretanje iz korena repozitorijuma:  python -m experiments.skupovi.run [broj_podela]
"""
import sys
from itertools import combinations, product
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn import datasets
from sklearn.model_selection import train_test_split

from experiments.wine.run import U, V, AREA, frank_log
from tnorme import schweizer_sklar

OUT = Path(__file__).resolve().parent
KVANTILI = (0.25, 0.50, 0.75)
MAX_TROJKI = 286


def ucitaj():
    w, b, i = datasets.load_wine(), datasets.load_breast_cancer(), datasets.load_iris()
    d = datasets.load_diabetes(scaled=False)
    k = [j for j, ime in enumerate(d.feature_names) if ime != "sex"]
    return {"Wine": (w.data, w.target), "Breast Cancer": (b.data, b.target),
            "Diabetes": (d.data[:, k], None), "Iris": (i.data, i.target)}


def tablica(op, donja, gornja, tacaka=1601):
    """Parametar kao funkcija Spirmanovog koeficijenta: gusta tablica i linearna interpolacija."""
    # sinh mreza je gusca oko proizvoda (z = 0)
    z = np.sinh(np.linspace(np.arcsinh(donja), np.arcsinh(gornja), tacaka))
    rho = np.array([12 * np.sum(AREA * op(U, V, t)) - 3 for t in z])
    if np.any(np.diff(rho) > 1e-9):
        raise ValueError("Spirmanov koeficijent nije monoton po parametru.")
    return rho[::-1], z[::-1]


L2 = np.log(2.0)
OPERATORI = {"Frank": (frank_log, 64.0, L2), "SS": (schweizer_sklar, 1.0, 0.5)}
TABLICE = {ime: tablica(op, -64.0, g) for ime, (op, g, _) in OPERATORI.items()}


def iz_rho(ime, rho, gornja=np.inf):
    return min(float(np.interp(rho, *TABLICE[ime])), gornja)


def linearni(rho, *x):
    """Linearni model sa predznakom; za n >= 3 koristi se samo rho >= 0."""
    P = np.prod(x, axis=0)
    if rho >= 0:
        return (1 - rho) * P + rho * np.min(x, axis=0)
    if len(x) > 2:
        return P
    return (1 + rho) * P - rho * np.maximum(x[0] + x[1] - 1, 0)


def podela(ime, X, y, seme):
    tr, te = train_test_split(X, test_size=0.3, random_state=seme, stratify=y)
    q = np.quantile(tr, KVANTILI, axis=0).T
    return tr, tr[:, :, None] <= q[None], te[:, :, None] <= q[None]


def posao(arg):
    ime, seme = arg
    X, y = ucitaj()[ime]
    tr, A, B = podela(ime, X, y, seme)
    k = X.shape[1]
    R = spearmanr(tr).statistic
    m = A.mean(0)                                   # marginalne ucestalosti [atribut, prag]
    rows = []
    trojke = list(combinations(range(k), 3))
    if len(trojke) > MAX_TROJKI:
        izbor = np.random.default_rng(2026).choice(len(trojke), MAX_TROJKI, replace=False)
        trojke = [trojke[i] for i in sorted(izbor)]
    for skup in list(combinations(range(k), 2)) + trojke:
        n = len(skup)
        K = list(product(range(3), repeat=n))
        x = [np.array([m[a, t[r]] for t in K]) for r, a in enumerate(skup)]
        Fa = np.array([np.all([A[:, a, t[r]] for r, a in enumerate(skup)], axis=0).mean() for t in K])
        Fb = np.array([np.all([B[:, a, t[r]] for r, a in enumerate(skup)], axis=0).mean() for t in K])
        rho = float(np.mean([R[a, b] for a, b in combinations(skup, 2)]))
        modeli = {"proizvod": np.prod(x, axis=0), "linearni": linearni(rho, *x), "ucestalost": Fa}
        for fam, (op, _, g3) in OPERATORI.items():
            z = iz_rho(fam, rho, g3 if n == 3 else np.inf)
            r = x[0]
            for b in x[1:]:
                r = op(r, b, z)
            modeli[fam] = r
        grupa = ("parovi " if n == 2 else "trojke ") + ("rho >= 0" if rho >= 0 else "rho < 0")
        rows += [(ime, seme, grupa, mod, 100 * np.abs(v - Fb).mean()) for mod, v in modeli.items()]
    d = pd.DataFrame(rows, columns=["skup", "seme", "grupa", "model", "mae"])
    return d.groupby(["skup", "seme", "grupa", "model"]).mae.agg(["mean", "size"]).reset_index()


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    with Pool() as pool:
        d = pd.concat(pool.map(posao, [(s, k) for s in ucitaj() for k in range(N)], chunksize=2))
    d = d.rename(columns={"mean": "mae", "size": "slucajeva"})
    d.to_csv(OUT / "po_podeli.csv", index=False, float_format="%.8g")
    s = d.pivot_table(index=["skup", "grupa", "seme"], columns="model", values="mae")
    zbir = s.groupby(["skup", "grupa"]).mean()
    zbir["prosecno_slucajeva"] = d[d.model == "proizvod"].groupby(["skup", "grupa"]).slucajeva.mean()
    for mod in ("linearni", "Frank", "SS"):
        zbir[f"{mod}_bolji_od_proizvoda_%"] = 100 * (s[mod] < s["proizvod"]).groupby(["skup", "grupa"]).mean()
    zbir.insert(0, "podela", s.groupby(["skup", "grupa"]).size())
    zbir.to_csv(OUT / "zbirno.csv", float_format="%.4f")
    print(zbir.round(2).to_string())
