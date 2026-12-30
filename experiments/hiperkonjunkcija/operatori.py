"""N-arni operatori hiperkonjunkcije i n-arna itost.

GL operator (Dujmovic, UGCD, simetrican slucaj):
  1 <= alfa <= alfa_P(n):  (1-lam) min + lam P,  lam = (alfa-1)/(alfa_P-1)   (niska hiperkonjunkcija)
  alfa_P(n) < alfa:        P^c,  c = ((n+1)/(n-(n-1)alfa))^(1/n) - 1         (visoka hiperkonjunkcija)

T-norme se racunaju preko zbira generatora, u logaritamskom obliku gde je to potrebno, da bi vrednosti
bile tacne i za veliko n. Ulaz X je matrica (broj_tacaka, n) sa vrednostima iz (0,1).
"""
import math

import numpy as np
from scipy.stats import qmc


def itost(sr, n):
    """N-arna itost operatora cija je srednja vrednost sr."""
    return (n - (n + 1) * sr) / (n - 1)


def sr_za_itost(alfa, n):
    return (n - (n - 1) * alfa) / (n + 1)


def itost_proizvoda(n):
    return itost(2.0 ** -n, n)


def itost_lukasijevica(n):
    return itost(1 / math.factorial(n + 1), n)


def tacke(n, m=15, seme=2027):
    """2^m Sobolovih tacaka u (0,1)^n."""
    return np.clip(qmc.Sobol(n, seed=seme).random(2 ** m), 1e-9, 1 - 1e-9)


def eksponent(alfa, n):
    return (1 / sr_za_itost(alfa, n)) ** (1 / n) - 1


def gl(alfa, X):
    """GL hiperkonjunkcija za zadatu n-arnu itost."""
    X = np.asarray(X, float)
    n = X.shape[1]
    aP = itost_proizvoda(n)
    P = X.prod(1)
    if alfa <= aP:
        lam = (alfa - 1) / (aP - 1)
        return (1 - lam) * X.min(1) + lam * P
    return P ** eksponent(alfa, n)


def _lse(E):
    M = E.max(1)
    return M + np.log(np.exp(E - M[:, None]).sum(1))


def frank(L, X):
    """L = ln s."""
    n = X.shape[1]
    if abs(L) < 1e-6:
        return X.prod(1)
    if L < 0:
        r, d = np.log(-np.expm1(L * X)), np.log(-np.expm1(L))
        return np.log1p(-np.exp(np.minimum(r.sum(1) - (n - 1) * d, -1e-300))) / L
    r, d = L * X + np.log(-np.expm1(-L * X)), L + np.log(-np.expm1(-L))
    return np.logaddexp(0, r.sum(1) - (n - 1) * d) / L


def schweizer_sklar(p, X):
    n, LX = X.shape[1], np.log(X)
    if abs(p) < 1e-6:
        return X.prod(1)
    if p < 0:
        E = p * LX
        M = E.max(1)
        S = np.exp(E - M[:, None]).sum(1) - (n - 1) * np.exp(-M)
        return np.exp((M + np.log(S)) / p)
    return np.maximum(0, (X ** p).sum(1) - n + 1) ** (1 / p)


def hamacher(p, X):
    if p == 0:
        return 1 / (1 + (1 / X - 1).sum(1))
    return p / (np.exp(np.log((p + (1 - p) * X) / X).sum(1)) - 1 + p)


def aczel_alsina(lam, X):
    return np.exp(-np.exp(_lse(lam * np.log(-np.log(X))) / lam))


def dombi(lam, X):
    return 1 / (1 + np.exp(_lse(lam * np.log(1 / X - 1)) / lam))


def yager(lam, X):
    return np.maximum(0, 1 - np.exp(_lse(lam * np.log1p(-X)) / lam))


def sugeno_weber(lam, X):
    n = X.shape[1]
    if abs(lam) < 1e-9:
        return np.maximum(0, X.sum(1) - n + 1)
    s = (np.log1p(lam * X) / np.log1p(lam)).sum(1) - n + 1
    return np.where(s > 0, np.expm1(s * np.log1p(lam)) / lam, 0)


def mayor_torrens(lam, X):
    k = X <= lam
    c = k.sum(1)
    return np.where(c == 0, X.min(1), np.maximum(0, (X * k).sum(1) - (c - 1) * lam))


# ime: (operator, prelazak sa u na parametar, donja i gornja granica za u); srednja vrednost opada po u
FAMILIJE = {
    "Frank": (frank, lambda u: u, -500, 500),
    "Schweizer-Sklar": (schweizer_sklar, lambda u: u, -150, 30),
    "Hamacher": (hamacher, math.exp, -30, 30),
    "Aczel-Alsina": (aczel_alsina, lambda u: math.exp(-u), -5, 4),
    "Dombi": (dombi, lambda u: math.exp(-u), -5, 4),
    "Yager": (yager, lambda u: math.exp(-u), -6, 3),
    "Sugeno-Weber": (sugeno_weber, lambda u: math.expm1(-u), -60, 30),
    "Mayor-Torrens": (mayor_torrens, lambda u: u, 0, 1),
}


def uskladi(ime, sr, X, koraka=36, tol=2e-5):
    """Clan familije sa istom srednjom vrednoscu na X. Vraca (parametar, vrednosti) ili None ako ga nema."""
    f, u_par, lo, hi = FAMILIJE[ime]
    with np.errstate(all="ignore"):
        if f(u_par(lo), X).mean() < sr - tol or f(u_par(hi), X).mean() > sr + tol:
            return None
        for _ in range(koraka):
            c = (lo + hi) / 2
            if f(u_par(c), X).mean() > sr:
                lo = c
            else:
                hi = c
        p = u_par((lo + hi) / 2)
        return p, f(p, X)
