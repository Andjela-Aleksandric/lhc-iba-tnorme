"""Uopsteni proizvod sa razlicitom zavisnoscu za svaki par atributa, i tezine atributa.

Blok-model je konveksna kombinacija po podelama skupa atributa na blokove sa znakom:

    T(x) = suma_k w_k * proizvod_B max(0, min_{i u B, s_i=+} x_i + min_{i u B, s_i=-} x_i - 1)

(minimum po praznom skupu je 1). U bloku se atributi istog znaka krecu zajedno, a atributi suprotnog
znaka suprotno. Svaki clan je n-kopula, pa su svi atomi nenegativni za svako n i za sve tezine.
Spirmanov koeficijent para (i,j) jednak je sumi w_k s_i s_j po podelama u kojima su i i j u istom bloku.

Izbor tezina za zadatu matricu R:
  1. najmanje kvadratno odstupanje od R (nula kada je R dostizna),
  2. medju takvima najveca tezina nezavisnosti,
  3. medju takvima najmanja ukupna tezina podela koje imaju blok sa oba znaka,
  4. medju takvima najmanja suma kvadrata (resenje je jedinstveno).
Za jednake nenegativne korelacije to je direktni LHC sa lambda = 1 - rho, a za dva atributa linearni model.
Dokazi su u docs/MATHEMATICAL_SCOPE.md, odeljak 5.
"""
from functools import lru_cache
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog, nnls


def _podele(el):
    if not el:
        yield []
        return
    prvi, ostali = el[0], el[1:]
    for r in range(len(ostali) + 1):
        for uz in combinations(ostali, r):
            for p in _podele([e for e in ostali if e not in uz]):
                yield [(prvi, *uz)] + p


@lru_cache(None)
def podele(n):
    """Sve podele skupa {0..n-1} na blokove sa znakom; prvi clan bloka ima znak +. Prva je nezavisnost."""
    out = []
    for p in _podele(list(range(n))):
        for znaci in product(*(product((1, -1), repeat=len(B) - 1) for B in p)):
            out.append(tuple((B, (1, *z)) for B, z in zip(p, znaci)))
    out.sort(key=lambda p: -len(p))
    return tuple(out)


@lru_cache(None)
def matrica_korelacija(n):
    """A[par, podela] = s_i s_j ako su i i j u istom bloku, inace 0."""
    par = {p: r for r, p in enumerate(combinations(range(n), 2))}
    A = np.zeros((len(par), len(podele(n))))
    for k, p in enumerate(podele(n)):
        for B, s in p:
            for a, b in combinations(range(len(B)), 2):
                A[par[B[a], B[b]], k] = s[a] * s[b]
    return A


def tezine(rho):
    """Tezine podela za vektor korelacija (parovi redom iz combinations). Vraca (w, ostvarene korelacije)."""
    rho = np.asarray(rho, float)
    n = int(round((1 + np.sqrt(1 + 8 * len(rho))) / 2))
    if len(rho) != n * (n - 1) // 2 or np.any(np.abs(rho) > 1) or not np.all(np.isfinite(rho)):
        raise ValueError("Potrebno je n(n-1)/2 korelacija iz [-1, 1].")
    A = matrica_korelacija(n)
    m, K = A.shape
    G = 1e5
    # 1. najblize dostizne korelacije (najmanji kvadrati, zbir tezina 1)
    w1, _ = nnls(np.vstack([A, G * np.ones(K)]), np.r_[rho, G], maxiter=100 * K)
    cilj = A @ (w1 / w1.sum())
    # 2. najveca tezina nezavisnosti (podela 0)
    c = np.zeros(K)
    c[0] = -1
    E = np.vstack([A, np.ones(K)])
    r2 = linprog(c, A_eq=E, b_eq=np.r_[cilj, 1.0], method="highs")
    if r2.status != 0:
        raise RuntimeError(r2.message)
    w0 = r2.x[0]
    # 3. sto manja tezina podela sa suprotnim znacima
    d = np.array([float(any(-1 in z for _, z in p)) for p in podele(n)])
    F = np.vstack([E[:, 1:], d[1:]])
    f = np.r_[cilj, 1.0 - w0]
    r3 = linprog(d[1:], A_eq=E[:, 1:], b_eq=f, method="highs")
    if r3.status != 0:
        raise RuntimeError(r3.message)
    # 4. najmanja suma kvadrata; uslovi ulaze u NNLS sa velikom tezinom G
    w, _ = nnls(np.vstack([G * F, np.eye(K - 1)]), np.r_[G * f, G * r3.fun, np.zeros(K - 1)], maxiter=100 * K)
    w = np.r_[w0, w]
    w /= w.sum()
    return w, A @ w


def dostizna(rho, tol=1e-7):
    """Da li postoji blok-model sa tacno ovim korelacijama."""
    return bool(np.max(np.abs(tezine(rho)[1] - np.asarray(rho, float))) < tol)


def blok(x, p):
    """Vrednost jedne podele p; x ima oblik (n, ...)."""
    r = np.ones(np.shape(x)[1:])
    for B, s in p:
        plus = np.min([x[i] for i, z in zip(B, s) if z > 0], axis=0)
        minus = [x[i] for i, z in zip(B, s) if z < 0]
        r = r * (np.maximum(plus + np.min(minus, axis=0) - 1, 0) if minus else plus)
    return r


def blok_model(x, w):
    x = np.asarray(x, float)
    return sum(t * blok(x, p) for t, p in zip(w, podele(len(x))) if t > 0)


def sa_tezinama(T, x, v):
    """Konjunkcija u kojoj atribut i ima tezinu v_i iz [0,1]:

        T_v(x) = suma_S prod_{i u S} v_i prod_{i van S} (1 - v_i) T(x na S, 1 van S)

    v_i = 1 znaci da je atribut potpuno obavezan, v_i = 0 da ne utice. To je vrednost IBA izraza
    presek_i (a_i ili ne v_i) u kome su v_i medjusobno nezavisni i nezavisni od atributa.
    """
    x, v = np.asarray(x, float), np.asarray(v, float)
    if np.any(v < 0) or np.any(v > 1):
        raise ValueError("Tezine moraju biti iz [0, 1].")
    r = 0.0
    for S in product((0, 1), repeat=len(x)):
        t = np.prod([a if s else 1 - a for a, s in zip(v, S)])
        if t > 0:
            r = r + t * T(np.array([xi if s else np.ones_like(xi) for xi, s in zip(x, S)]))
    return r
