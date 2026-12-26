"""Provera odluke: da li bolji model preseka daje i bolji izbor izmedu grupa.

Izraz: (svi obavezni atributi) i (bar jedan pozeljni). Ocena grupe g je procena udela njenih clanova koji
ispunjavaju izraz. Model zna samo ucestalosti pojedinacnih atributa u grupi i korelacije unutar grupa
(zajednicke za sve grupe), sve na delu za obuku. Tacna vrednost je udeo na delu za proveru.
Grupe: Diamonds boja x brusenje, Housing 20 geografskih oblasti, Loans savezne drzave sa bar 150 redova.
Atributi: Diamonds 7 (4+3), Housing 7 (4+3), Loans 10 slucajnih od 20 (5+5).
Prag svakog atributa je slucajno kvantil 0,50, 0,75 ili 0,90. "isti" smer: x <= prag za sve atribute,
"mesoviti": za svaki atribut slucajno x <= prag ili x >= odgovarajuci gornji prag.
Mere po izrazu: greska ocene (p.p.), izbor najbolje grupe (%), gubitak zbog pogresnog izbora (p.p.),
tacno uredjeni parovi grupa (%), pogresno prihvacene ili odbijene grupe (%) uz prag jednak ukupnom udelu na
obuci. 20 slucajnih podela 50/50 po grupama, 30 izraza za svaki smer.
Pokretanje iz korena repozitorijuma:  python -m experiments.odluka.odluka
"""
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata
from sklearn.cluster import KMeans

from experiments.odluka.modeli import JEDNA, izraz, izraz_dogadjaji, presek, uzorak
from experiments.odluka.podaci import krediti
from experiments.parovi.run import PODACI

OUT = Path(__file__).resolve().parent
PODELA, IZRAZA = 20, 30
NIVOI = np.array([0.50, 0.75, 0.90])
OBLIK = {"Diamonds": (4, 3), "Housing": (4, 3), "Loans": (5, 5)}


def skup(ime):
    if ime == "Diamonds":
        d = pd.read_csv(PODACI / "diamonds.csv").drop_duplicates()
        X, g = d.select_dtypes("number").to_numpy(float), (d.color + "/" + d.cut).to_numpy()
    elif ime == "Housing":
        d = pd.read_csv(PODACI / "housing.csv").drop_duplicates().select_dtypes("number").dropna()
        g = KMeans(20, n_init=10, random_state=2026).fit_predict(d[["longitude", "latitude"]])
        X = d.drop(columns=["longitude", "latitude"]).to_numpy(float)
    else:
        X, g = krediti()
    ime_g, g = np.unique(g, return_inverse=True)
    dovoljno = np.flatnonzero(np.bincount(g) >= 150)
    zadrzi = np.isin(g, dovoljno)
    return X[zadrzi], np.unique(g[zadrzi], return_inverse=True)[1]


def korelacije_unutar(X, g):
    """Spirmanovi koeficijenti od rangova unutar svake grupe, svedenih na [0, 1]."""
    U = np.empty_like(X)
    for k in range(g.max() + 1):
        i = g == k
        U[i] = (rankdata(X[i], axis=0) - 0.5) / i.sum() - 0.5
    return np.corrcoef(U.T)


def mere(ocena, tacno, prag):
    i, j = np.triu_indices(len(tacno), 1)
    razl = tacno[i] != tacno[j]
    znak = np.sign(ocena[i] - ocena[j])[razl] * np.sign(tacno[i] - tacno[j])[razl]
    izbor = int(np.argmax(ocena))
    return (100 * np.abs(ocena - tacno).mean(), 100.0 * (tacno[izbor] == tacno.max()),
            100 * (tacno.max() - tacno[izbor]), 100 * ((znak > 0) + 0.5 * (znak == 0)).mean(),
            100 * ((ocena >= prag) != (tacno >= prag)).mean())


MERE = ["greska_pp", "tacan_izbor_%", "gubitak_pp", "tacni_parovi_%", "pogresna_odluka_%"]


def posao(arg):
    ime, r = arg
    X, g = skup(ime)
    G, d = g.max() + 1, X.shape[1]
    red = np.random.default_rng([2026, r]).permutation(len(X))
    obuka = np.zeros(len(X), bool)
    for k in range(G):
        i = red[g[red] == k]
        obuka[i[: len(i) // 2]] = True
    tr, te, gt, gv = X[obuka], X[~obuka], g[obuka], g[~obuka]
    R0 = korelacije_unutar(tr, gt)
    udeo = lambda E, h: np.array([np.bincount(h, e, G) for e in E.T]) / np.bincount(h, minlength=G)
    b_obav, b_poz = OBLIK[ime]
    n = b_obav + b_poz
    M, P = range(b_obav), range(b_obav, n)
    out = []
    for smer in ("isti", "mesoviti"):
        rng = np.random.default_rng([2026, len(smer)])       # isti izrazi u svim podelama
        for s in range(IZRAZA):
            S = rng.permutation(d)[:n]
            q = rng.choice(NIVOI, n)
            z = np.ones(n) if smer == "isti" else rng.choice([-1.0, 1.0], n)
            A, B = tr[:, S] * z, te[:, S] * z
            prag = np.array([np.quantile(A[:, i], q[i]) for i in range(n)])
            A, B = A <= prag, B <= prag
            p = udeo(A.astype(float), gt)
            R = R0[np.ix_(S, S)] * np.outer(z, z)
            fA, fB = izraz_dogadjaji(A, M, P), izraz_dogadjaji(B, M, P)
            tacno, c = udeo(fB[:, None].astype(float), gv)[0], fA.mean()
            v = {"ucestalost": udeo(fA[:, None].astype(float), gt)[0]}
            for mod in JEDNA:
                v[mod] = izraz(presek(mod, p, R), M, P)
            Z = uzorak(R)
            v["Gaus"] = np.array([izraz_dogadjaji(Z <= norm.ppf(t), M, P).mean() for t in p.T])
            for mod, x in v.items():
                out.append((ime, r, smer, s, mod, *mere(np.round(x, 12), tacno, c), 100 * tacno.mean()))
    return pd.DataFrame(out, columns=["skup", "podela", "smer", "izraz", "model", *MERE, "srednji_udeo_%"])


if __name__ == "__main__":
    with Pool() as pool:
        d = pd.concat(pool.map(posao, [(i, r) for i in OBLIK for r in range(PODELA)], chunksize=1))
    pp = d.groupby(["skup", "smer", "podela", "model"])[MERE + ["srednji_udeo_%"]].mean().reset_index()
    pp.to_csv(OUT / "odluka_po_podeli.csv", index=False, float_format="%.6g")
    z = pp.groupby(["skup", "smer", "model"])[MERE + ["srednji_udeo_%"]].mean().reset_index()
    z.to_csv(OUT / "odluka.csv", index=False, float_format="%.4f")
    print(z.round(2).to_string())
    print({i: skup(i)[1].max() + 1 for i in OBLIK})
