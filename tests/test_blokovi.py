"""Provere za blokovi.py i odeljak 5 dokumenta MATHEMATICAL_SCOPE.md."""
from itertools import combinations

import numpy as np
import pytest

import tnorme as tn
from blokovi import blok, blok_model, dostizna, matrica_korelacija, podele, sa_tezinama, tezine
from experiments.parovi.run import delovi, gausova
from experiments.skupovi.run import linearni
from granice import dopustiv
from n_arno import atoms, nary_assoc

RNG = np.random.default_rng(5)


def ulaz(n, N=4000):
    X = RNG.random((n, N))
    X[:, :N // 4] = RNG.choice([0, 0.25, 0.5, 0.75, 1], (n, N // 4))
    return X


@pytest.mark.parametrize("n", range(2, 6))
def test_svaki_clan_ima_nenegativne_atome(n):
    X = ulaz(n, 1000)
    for p in podele(n):
        assert atoms(lambda Y: blok(Y, p), X).min() > -1e-12


def test_broj_podela():
    assert [len(podele(n)) for n in range(2, 7)] == [3, 11, 49, 257, 1539]


@pytest.mark.parametrize("n", range(2, 6))
def test_zadate_korelacije(n):
    for _ in range(15):
        A = matrica_korelacija(n)
        rho = A @ RNG.dirichlet(np.full(A.shape[1], 0.3))
        w, r = tezine(rho)
        assert w.min() >= 0 and abs(w.sum() - 1) < 1e-12
        assert np.allclose(r, rho, atol=1e-6)
        assert atoms(lambda Y: blok_model(Y, w), ulaz(n, 500)).min() > -1e-12


def test_spirman_para_iz_uzorka():
    """Korelacija binarne marginale jednaka je zadatoj: integral na mrezi srednjih tacaka."""
    rho = (0.6, -0.2, 0.1)
    w, _ = tezine(rho)
    g = (np.arange(600) + 0.5) / 600
    U, V = np.meshgrid(g, g)
    for r, (i, j) in enumerate(combinations(range(3), 2)):
        X = np.ones((3, *U.shape))
        X[i], X[j] = U, V
        assert abs(12 * blok_model(X, w).mean() - 3 - rho[r]) < 1e-4


@pytest.mark.parametrize("n", range(2, 6))
@pytest.mark.parametrize("rho", [0.0, 0.3, 0.8, 1.0])
def test_jednake_korelacije_daju_lhc(n, rho):
    w, _ = tezine([rho] * (n * (n - 1) // 2))
    X = ulaz(n)
    assert np.allclose(blok_model(X, w), (1 - rho) * X.prod(0) + rho * X.min(0), atol=1e-6)


@pytest.mark.parametrize("rho", [-1.0, -0.4, 0.0, 0.7])
def test_dva_atributa_linearni_model(rho):
    X = ulaz(2)
    assert np.allclose(blok_model(X, tezine([rho])[0]), linearni(rho, *X), atol=1e-6)


def test_uslov_za_tri_atributa():
    """Dostizno ako i samo ako vaze cetiri nejednakosti trougla."""
    for _ in range(300):
        a, b, c = RNG.uniform(-1, 1, 3)
        m = min(1 + a + b + c, 1 + a - b - c, 1 - a + b - c, 1 - a - b + c)
        if abs(m) > 1e-3:
            assert dostizna((a, b, c)) == (m > 0)


def test_permutacija_atributa():
    rho = {(0, 1): 0.5, (0, 2): -0.3, (1, 2): -0.6}
    X = ulaz(3)
    r = blok_model(X, tezine([rho[p] for p in combinations(range(3), 2)])[0])
    q = [2, 0, 1]
    rq = [rho[tuple(sorted((q[i], q[j])))] for i, j in combinations(range(3), 2)]
    assert np.allclose(blok_model(X[q], tezine(rq)[0]), r, atol=1e-6)


@pytest.mark.parametrize("n", [2, 3, 4])
def test_tezine_atributa(n):
    X = ulaz(n)
    v = RNG.random(n)
    p = 1.0 / (n - 1)
    assert dopustiv("Schweizer-Sklar", p, n)
    for T in (lambda Y: 0.4 * Y.prod(0) + 0.6 * Y.min(0), nary_assoc(tn.schweizer_sklar, p)):
        r = sa_tezinama(T, X, v)
        assert np.all(r >= T(X) - 1e-12) and np.all(r <= 1 + 1e-12)
        assert np.allclose(sa_tezinama(T, X, np.ones(n)), T(X))
        assert np.allclose(sa_tezinama(T, X, np.zeros(n)), 1)
        bez = v.copy()
        bez[0] = 0
        Y = X.copy()
        Y[0] = 0
        assert np.allclose(sa_tezinama(T, X, bez), sa_tezinama(T, Y, bez))
        assert np.all(sa_tezinama(T, np.minimum(X + 0.05, 1), v) >= r - 1e-12)
    assert np.allclose(sa_tezinama(lambda Y: Y.prod(0), X, v), np.prod(1 - v[:, None] * (1 - X), axis=0))


def test_odsecanje_i_tezine_izraza():
    """Greska izraza sum a_S p_S posle odsecanja najvise je N(x) za sve koeficijente iz [0,1]."""
    X = ulaz(4)
    P = atoms(nary_assoc(tn.frank, 5.0), X)
    N = np.maximum(-P, 0).sum(0)
    assert N.max() > 1e-3
    Q = np.maximum(P, 0)
    for _ in range(50):
        a = RNG.random(16)
        assert np.all(np.abs(a @ Q - a @ P) <= N + 1e-12)
        assert np.all(np.abs(a @ (Q / Q.sum(0)) - a @ P) <= N + 1e-12)


def test_delovi_nemaju_zajednickih_redova():
    d = delovi(np.zeros((997, 2)))
    assert len(d) == 10 and sorted(np.concatenate(d)) == list(range(997))


def test_gausova_kopula():
    """Za dva atributa C(1/2,1/2) = 1/4 + arcsin(r)/(2 pi), za tri zavisnosti formula Separda."""
    r = np.array([0.5, -0.3, 0.2])
    rho = 6 / np.pi * np.arcsin(r / 2)
    assert abs(gausova(rho[:1], np.full((2, 1), 0.5))[0] - (0.25 + np.arcsin(0.5) / (2 * np.pi))) < 1e-3
    assert abs(gausova(rho, np.full((3, 1), 0.5))[0] - (0.125 + np.arcsin(r).sum() / (4 * np.pi))) < 1e-3


def test_primer_iz_dokumenta():
    w, _ = tezine((0.6, 0.3, 0.3))
    x = ulaz(3)
    a, b, c = x
    assert np.allclose(blok_model(x, w), 0.4 * a * b * c + 0.3 * np.minimum(a, b) * c + 0.3 * x.min(0), atol=1e-6)


def test_pozitivne_korelacije_za_tri_atributa():
    """Ako je sve dostizno pozitivnim znacima, model ne uvodi suprotne znake."""
    znak = np.array([any(-1 in z for _, z in p) for p in podele(3)])
    for _ in range(50):
        w = RNG.dirichlet(np.ones(5))
        a, r12, r13, r23 = w[0], w[0] + w[1], w[0] + w[2], w[0] + w[3]
        if 1 + 2 * min(r12, r13, r23) - r12 - r13 - r23 >= 0:
            assert tezine((r12, r13, r23))[0][znak].sum() < 1e-6
