"""N-arne konstrukcije i Mobijusova inverzija IBA atoma.

Za asocijativne t-norme n-arni operator je iteracija binarnog operatora.
Direktna n-arna LHC definisana je zasebno kao konveksna kombinacija
minimum-kopule i kopule nezavisnosti.
"""
import numpy as np
from tnorme import *
from poredjenje import param_for_alpha, INTERVALI, OVDE


def nary_assoc(f, p):
    """N-arna iteracija asocijativnog binarnog operatora.

    Pozivalac je odgovoran da obezbedi asocijativnost f za dati parametar p.
    X mora biti matrica dimenzija (n, broj_tacaka).
    """
    def T(X):
        X = np.asarray(X, dtype=float)
        if X.ndim != 2 or X.shape[0] < 1:
            raise ValueError("X mora biti matrica oblika (n, N), sa n >= 1.")
        out = X[0]
        for i in range(1, X.shape[0]):
            out = f(out, X[i], p)
        return out
    return T


def nary_lhc(lam):
    """Direktna n-arna LHC: (1-lam) min_i(x_i) + lam prod_i(x_i).

    Nije iteracija binarne LHC. Za lam u [0,1] ovo je konveksna kombinacija
    dve n-kopule, pa su sve odgovarajuce IBA atomske mase nenegativne.
    """
    if not np.isscalar(lam) or not np.isfinite(lam) or not 0.0 <= lam <= 1.0:
        raise ValueError("lam mora biti konacan skalar iz [0, 1].")
    lam = float(lam)

    def T(X):
        X = np.asarray(X, dtype=float)
        if X.ndim != 2 or X.shape[0] < 1:
            raise ValueError("X mora biti matrica oblika (n, N), sa n >= 1.")
        return (1.0 - lam) * X.min(axis=0) + lam * X.prod(axis=0)
    return T


def nary_pw(mu):
    """Direktna n-arna mesavina proizvoda i W_n; ne garantuje n-kopulu za n>=3."""
    if not np.isscalar(mu) or not np.isfinite(mu) or not 0.0 <= mu <= 1.0:
        raise ValueError("mu mora biti konacan skalar iz [0, 1].")
    mu = float(mu)
    return lambda X: (1.0 - mu) * np.asarray(X).prod(axis=0) + mu * np.maximum(
        np.asarray(X).sum(axis=0) - (np.asarray(X).shape[0] - 1), 0
    )


def nary_wd(v):
    """Direktna n-arna mesavina W_n i drasticnog preseka D_n."""
    if not np.isscalar(v) or not np.isfinite(v) or not 0.0 <= v <= 1.0:
        raise ValueError("v mora biti konacan skalar iz [0, 1].")
    v = float(v)

    def T(X):
        X = np.asarray(X, dtype=float)
        if X.ndim != 2 or X.shape[0] < 1:
            raise ValueError("X mora biti matrica oblika (n, N), sa n >= 1.")
        n = X.shape[0]
        W = np.maximum(X.sum(axis=0) - (n - 1), 0.0)
        cnt_lt1 = (X < 1).sum(axis=0)
        D = np.where(cnt_lt1 <= 1, X.min(axis=0), 0.0)
        return (1.0 - v) * W + v * D
    return T


def atoms(Tn, X):
    """Vraca Mobiusove atome za skup ulaza X oblika (n,N).

    Svaka kolona mora pripadati [0,1]^n. Funkcija racuna preseke po svim
    nadskupovima i zatim primenjuje Mobiusovu inverziju.
    """
    X = np.asarray(X, dtype=float)
    if X.ndim != 2 or X.shape[0] < 1 or X.shape[1] < 1:
        raise ValueError("X mora biti neprazna matrica oblika (n, N).")
    if not np.all(np.isfinite(X)):
        raise ValueError("X mora sadrzati samo konacne vrednosti.")
    if np.any((X < 0.0) | (X > 1.0)):
        raise ValueError("Sve koordinate X moraju pripadati [0, 1].")

    n, N = X.shape
    I = np.empty((2 ** n, N), dtype=float)
    for m in range(2 ** n):
        Y = np.ones_like(X)
        for i in range(n):
            if m >> i & 1:
                Y[i] = X[i]
        I[m] = Tn(Y)
    for i in range(n):
        b = 1 << i
        for m in range(2 ** n):
            if not m & b:
                I[m] -= I[m | b]
    return I


def nary_lhc_atoms_closed_form(X, lam):
    """Closed form of every atom of the direct n-ary LHC.

    Independent of the Mobius-inversion implementation in atoms().
    Row m corresponds to the subset encoded by the bits of integer m.
    """
    X = np.asarray(X, dtype=float)
    if X.ndim != 2 or X.shape[0] < 1 or X.shape[1] < 1:
        raise ValueError("X mora biti neprazna matrica oblika (n, N).")
    if not np.all(np.isfinite(X)) or np.any((X < 0.0) | (X > 1.0)):
        raise ValueError("Sve koordinate X moraju biti konacne i u [0, 1].")
    if not np.isscalar(lam) or not np.isfinite(lam) or not 0.0 <= lam <= 1.0:
        raise ValueError("lam mora biti konacan skalar iz [0, 1].")
    lam = float(lam)
    n, N = X.shape
    result = np.empty((2**n, N), dtype=float)
    for mask in range(2**n):
        selected = [i for i in range(n) if (mask >> i) & 1]
        complement = [i for i in range(n) if not ((mask >> i) & 1)]
        if selected:
            min_selected = X[selected].min(axis=0)
            product_selected = X[selected].prod(axis=0)
        else:
            min_selected = np.ones(N)
            product_selected = np.ones(N)
        if complement:
            max_complement = X[complement].max(axis=0)
            product_complement = (1.0-X[complement]).prod(axis=0)
        else:
            max_complement = np.zeros(N)
            product_complement = np.ones(N)
        result[mask] = ((1.0-lam) * np.maximum(min_selected-max_complement, 0.0)
                        + lam * product_selected*product_complement)
    return result
def points(n, N, rng):
    X = rng.random((n, N))
    d = np.tile(np.linspace(0.01, 0.99, 99), (n, 1))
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
                    mn = At.min(axis=0)
                    rows.append(dict(interval=iv, t=t, alpha=a, operator=name, n=n,
                                     min_atom=float(mn.min()), udeo_neg=float(np.mean(mn < -1e-10))))
        print(iv, "gotovo", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OVDE / "rezultati_n_arno.csv", index=False)

    # Ovaj prag je prag detekcije na konkretnom uzorku, ne analiticka granica.
    mu_prag_detekcije_na_uzorku = {}
    for n in (3, 4, 5, 6):
        X = points(n, 200_000, rng)
        lo, hi = 0.0, 1.0
        for _ in range(40):
            m = (lo + hi) / 2
            if atoms(nary_pw(m), X).min() < -1e-13:
                hi = m
            else:
                lo = m
        mu_prag_detekcije_na_uzorku[n] = lo
    print("mu_prag_detekcije_na_uzorku po n:", mu_prag_detekcije_na_uzorku)
    pd.Series(mu_prag_detekcije_na_uzorku).to_csv(OVDE / "mu_prag_detekcije_na_uzorku.csv")
