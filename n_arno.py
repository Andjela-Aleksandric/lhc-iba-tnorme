"""Nenegativnost atoma (t5) za n = 2..5 atributa.

Za asocijativne t-norme n-arni GP je iteracija binarnog. LHC i P-W mesavina su definisani
direktno kao n-arne mesavine:  (1-l) min + l prod,   (1-m) prod + m max(0, sum x - (n-1)).
"""
import numpy as np, pandas as pd
from tnorme import *
from poredjenje import param_for_alpha, INTERVALI, OVDE

def nary_assoc(f, p):
    def T(X):                      # X: (n, N)
        out = X[0]
        for i in range(1, X.shape[0]):
            out = f(out, X[i], p)
        return out
    return T

def nary_lhc(l):    return lambda X: (1 - l) * X.min(0) + l * X.prod(0)
def nary_pw(m):     return lambda X: (1 - m) * X.prod(0) + m * np.maximum(X.sum(0) - (X.shape[0] - 1), 0)
def nary_wd(v):
    def T(X):
        n = X.shape[0]
        W = np.maximum(X.sum(0) - (n - 1), 0)
        cnt_lt1 = (X < 1).sum(0)
        D = np.where(cnt_lt1 <= 1, X.min(0), 0.0)   # n-arna drasticna: min ako su svi osim najvise jednog = 1
        return (1 - v) * W + v * D
    return T

def atoms(Tn, X):
    n, N = X.shape
    I = np.empty((2 ** n, N))
    for m in range(2 ** n):
        Y = np.ones_like(X)
        for i in range(n):
            if m >> i & 1: Y[i] = X[i]
        I[m] = Tn(Y)
    for i in range(n):              # Mobijusova inverzija po nadskupovima
        b = 1 << i
        for m in range(2 ** n):
            if not m & b:
                I[m] -= I[m | b]
    return I                         # I[m] = atom za skup m

def points(n, N, rng):
    X = rng.random((n, N))
    d = np.tile(np.linspace(0.01, 0.99, 99), (n, 1))       # dijagonala
    return np.concatenate([X, d], axis=1)

if __name__ == "__main__":
    rng = np.random.default_rng(7)
    PTS = {n: points(n, 100_000, rng) for n in (2, 3, 4, 5)}
    rows = []
    for iv in ("M-P", "P-W"):
        I = INTERVALI[iv]
        for t in np.round(np.linspace(0, 1, 11), 3):
            a = I["a0"] + t * (I["a1"] - I["a0"])
            cand = {"baseline": nary_lhc(t) if iv == "M-P" else nary_pw(t)}
            for fam in FAM:
                p = param_for_alpha(fam, a)
                if p is not None:
                    cand[fam] = nary_assoc(FAM[fam]["f"], p)
            for name, Tn in cand.items():
                for n, X in PTS.items():
                    At = atoms(Tn, X)
                    mn = At.min(0)
                    rows.append(dict(interval=iv, t=t, alpha=a, operator=name, n=n,
                                     min_atom=float(mn.min()), udeo_neg=float(np.mean(mn < -1e-10))))
        print(iv, "gotovo", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OVDE / "rezultati_n_arno.csv", index=False)

    # prag detekcije na uzorku: najveci mu za koji na OVOM uzorku nije nadjen negativan atom.
    # Teorijski prag za direktnu mesavinu P i W je tacno nula za svako n >= 3 (Stav 5).
    mu_prag_detekcije_na_uzorku = {}
    for n in (3, 4, 5, 6):
        X = points(n, 200_000, rng)
        lo, hi = 0.0, 1.0
        for _ in range(40):
            m = (lo + hi) / 2
            if atoms(nary_pw(m), X).min() < -1e-13: hi = m
            else: lo = m
        mu_prag_detekcije_na_uzorku[n] = lo
    print("mu_prag_detekcije_na_uzorku po n:", mu_prag_detekcije_na_uzorku)
    pd.Series(mu_prag_detekcije_na_uzorku).to_csv(OVDE / "mu_prag_detekcije_na_uzorku.csv")
