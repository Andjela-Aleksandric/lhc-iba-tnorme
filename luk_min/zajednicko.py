"""Zajednicke funkcije za eksperimente na intervalu od Lukasijevicеve t-norme do minimuma (W -> M).

Konjunktivnost alpha ide od 1 (M) do 3/2 (W). Clan svake familije bira se po konjunktivnosti,
isto kao u poredjenje.py. Linearna osnova na celom intervalu je direktna n-arna mesavina
    B_t(x) = (1 - t) min_i x_i + t max(0, sum_i x_i - (n - 1)),   alpha(B_t) = 1 + t/2.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import numpy as np
from scipy.optimize import minimize
from tnorme import FAM, TM, TL
from n_arno import atoms, nary_assoc
from poredjenje import param_for_alpha

TOL = 1e-10          # atom manji od -TOL smatra se negativnim

def nary_mw(t):
    return lambda X: (1 - t) * X.min(0) + t * np.maximum(X.sum(0) - (X.shape[0] - 1), 0.0)

def operator(fam, alpha):
    """n-arni operator za familiju (ili 'osnova') sa zadatom konjunktivnoscu; None ako ga nema."""
    if fam == "osnova":
        return nary_mw(2 * (alpha - 1)), 2 * (alpha - 1)
    p = param_for_alpha(fam, alpha)
    if p is None:
        return None, None
    return nary_assoc(FAM[fam]["f"], p), p

def tacke(n, N, rng):
    """Uniformne tacke + tacke uz ivice kocke (gde negativni atomi najcesce nastaju)."""
    U = rng.random((n, N))
    E = rng.random((n, N))
    eps = 10.0 ** rng.uniform(-4, -0.5, size=(n, N))
    ivica = np.where(E < 0.33, eps * rng.random((n, N)),
             np.where(E < 0.66, 1 - eps * rng.random((n, N)), rng.random((n, N))))
    d = np.tile(np.linspace(0.005, 0.995, 199), (n, 1))
    return np.concatenate([U, ivica, d], axis=1)

def najmanji_atom(Tn, n, rng, N=20000, lokalno=6):
    """Najmanja vrednost atoma na [0,1]^n: slucajna pretraga + lokalna optimizacija.
    Vraca (vrednost, tacka, skup S)."""
    X = tacke(n, N, rng)
    A = atoms(Tn, X)
    flat = np.argsort(A, axis=None)[: 4 * lokalno]
    best = (A.min(), X[:, np.unravel_index(A.argmin(), A.shape)[1]].copy(),
            int(np.unravel_index(A.argmin(), A.shape)[0]))
    seen = set()
    for f in flat:
        m, k = np.unravel_index(f, A.shape)
        if (m, k // 50) in seen: continue
        seen.add((m, k // 50))
        if len(seen) > lokalno: break
        fun = lambda z, m=m: atoms(Tn, np.clip(z, 0, 1).reshape(n, 1))[m, 0]
        try:
            r = minimize(fun, X[:, k], method="Nelder-Mead",
                         options=dict(xatol=1e-12, fatol=1e-15, maxiter=4000))
            v = fun(r.x)
            if v < best[0]:
                best = (v, np.clip(r.x, 0, 1), int(m))
        except Exception:
            pass
    return best
