"""Zajednicki modeli preseka za vise atributa i vrednost logickog izraza (obavezni i pozeljni atributi).

presek(model, p, R) vraca funkciju T_K: za podskup atributa K daje procenu ucestalosti preseka.
  proizvod     nezavisni atributi
  linearni     LHC sa jednom srednjom korelacijom (proizvod ako je ona negativna)
  Frank, SS    jedna srednja korelacija, parametar u tacnoj granici za n atributa
Gausova kopula racuna se na Sobolovim tackama, pa se svaki izraz ocenjuje direktno (funkcija uzorak).
"""
from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.stats import norm, qmc

from experiments.parovi.run import gornja
from experiments.skupovi.run import OPERATORI, iz_rho

JEDNA = ("proizvod", "linearni", "Frank", "SS")


@lru_cache(None)
def gornja_n(fam, n):
    return gornja(fam, n)


def srednja(R):
    return float(R[np.triu_indices(len(R), 1)].mean())


def presek(model, p, R):
    """p ima oblik (n, G): ucestalosti n dogadjaja u G grupa. Vraca T(K) oblika (G,)."""
    n, rho = len(p), srednja(R)
    if model == "proizvod" or (model == "linearni" and rho < 0):
        return lambda K: np.prod(p[list(K)], axis=0)
    if model == "linearni":
        return lambda K: (1 - rho) * np.prod(p[list(K)], axis=0) + rho * np.min(p[list(K)], axis=0)
    op = OPERATORI[model][0]
    z = iz_rho(model, rho, gornja_n(model, n))

    def T(K):
        r = p[K[0]]
        for i in K[1:]:
            r = op(r, p[i], z)
        return r
    return T


@lru_cache(None)
def normalne(n, m=14):
    return norm.ppf(qmc.Sobol(n, seed=2026).random_base2(m))


def uzorak(R):
    """Tacke sa Gausovom zavisnoscu i standardnim normalnim marginalama; R su Spirmanovi koeficijenti."""
    S = 2 * np.sin(np.pi * R / 6)
    np.fill_diagonal(S, 1.0)
    e, Q = np.linalg.eigh(S)
    L = Q * np.sqrt(np.maximum(e, 1e-12))
    L /= np.sqrt((L ** 2).sum(1))[:, None]
    return normalne(len(R)) @ L.T


def izraz(T, obavezni, pozeljni):
    """Vrednost izraza (svi obavezni) i (bar jedan pozeljni), ukljucenjem i iskljucenjem."""
    M = tuple(obavezni)
    return sum((-1) ** (r + 1) * T(M + J) for r in range(1, len(pozeljni) + 1)
               for J in combinations(tuple(pozeljni), r))


def izraz_dogadjaji(E, obavezni, pozeljni):
    """Isti izraz za logicku matricu dogadjaja E[red, atribut]."""
    return E[:, list(obavezni)].all(1) & E[:, list(pozeljni)].any(1)
