"""Provere tvrdnji iz docs/MATHEMATICAL_SCOPE.md: granice, svedoci, linearni model i skupovi podataka."""
from itertools import product

import numpy as np
import pytest

import tnorme as tn
from granice import dopustiv, parametar
from n_arno import atoms, nary_assoc
from poredjenje import V
from ugcd import CC_DUJMOVIC, UGCD
from experiments.atomi.svedoci import najmanji_na_granici, svedok
from experiments.skupovi.run import iz_rho, linearni, OPERATORI
from experiments.wine.run import AREA, U
from experiments.wine.run import V as VV

SVE = ["osnova"] + list(tn.FAM)


@pytest.mark.parametrize("fam", SVE)
@pytest.mark.parametrize("n", range(2, 9))
def test_granica_sa_obe_strane(fam, n):
    assert najmanji_na_granici(fam, n, np.random.default_rng(n)) > -1e-10
    s = svedok(fam, n)
    if s is None:
        assert n == 2 and fam in ("osnova", "Mayor-Torrens", "Frank")
        return
    p, potvrdjeni, negirani, vrednost = s
    assert not dopustiv(fam, float(p), n)
    assert vrednost < 0
    assert len(potvrdjeni) + len(negirani) <= n


@pytest.mark.parametrize("fam", ["Yager", "Mayor-Torrens", "Schweizer-Sklar", "Sugeno-Weber"])
def test_svedok_kroz_implementaciju_operatora(fam):
    """Tacka iz dokaza daje negativan atom i u kodu koji se koristi u eksperimentima."""
    p, S, N, v = svedok(fam, 4)
    x = np.array([[float(z)] for z in S + N])
    maska = (1 << len(S)) - 1
    assert atoms(nary_assoc(tn.FAM[fam]["f"], float(p)), x)[maska, 0] == pytest.approx(float(v), rel=1e-6)


def test_dopustivost_za_tri_atributa_je_slabija_od_3_kopule():
    b = [(.84, .90), (.66, .72), (.44, .50)]
    zapremina = lambda T: sum((-1)**sum(e) * T([b[i][1 - e[i]] for i in range(3)]) for e in product((0, 1), repeat=3))
    assert zapremina(min) == pytest.approx(0, abs=1e-12)
    assert zapremina(lambda x: max(0, sum(x) - 2)) == pytest.approx(-.06)
    assert parametar("osnova", 3)[0] == .5


def test_yager_n3_dovoljnost_na_gustoj_mrezi():
    """Prazan atom u generatorskim koordinatama za granicni parametar, sve cetiri grane dokaza."""
    beta = np.log2(1.5)
    g = lambda t: np.minimum(t, 1)**beta
    z = np.linspace(0, 1, 121)
    a, b, c = np.meshgrid(z, z, z, indexing="ij")
    E = g(a) + g(b) + g(c) - g(a+b) - g(a+c) - g(b+c) + g(a+b+c)
    assert E.min() > -1e-12


@pytest.mark.parametrize("rho", [-1., -.6, -.1, 0., .3, 1.])
def test_linearni_model_ima_zadati_spirmanov_koeficijent(rho):
    assert 12 * V(lambda x, y, r: linearni(r, x, y), rho) - 3 == pytest.approx(rho, abs=3e-6)


@pytest.mark.parametrize("fam", ["Frank", "SS"])
def test_tablica_parametra(fam):
    for rho in (-.9, -.4, -.05, .05, .4, .9):
        z = iz_rho(fam, rho)
        assert 12 * np.sum(AREA * OPERATORI[fam][0](U, VV, z)) - 3 == pytest.approx(rho, abs=1e-4)


def test_dujmoviceva_drasticna_konjunkcija():
    x = np.linspace(0, 1, 11)
    assert np.array_equal(CC_DUJMOVIC(x, 1.0), (x == 1).astype(float))
    assert np.array_equal(UGCD["CC"](x, np.ones_like(x)), x)


def test_najveci_defekt_asocijativnosti_lhc():
    """Najveci defekt je oko 0,0490 za lambda oko 0,44, a ne za lambda = 1/2 (0,0481)."""
    H = lambda a, b, l: (1-l)*np.minimum(a, b) + l*a*b
    D = lambda a, b, c, l: np.abs(H(H(a, b, l), c, l) - H(a, H(b, c, l), l))
    g = np.linspace(0, 1, 501)
    x, z = np.meshgrid(g, g)
    # Najvece vrednosti su na x = y; ceo kub se proverava na redjoj mrezi.
    po_lambda = {l: D(x, x, z, l).max() for l in np.round(np.arange(.3, .61, .02), 2)}
    assert max(po_lambda, key=po_lambda.get) in (.42, .44, .46)
    assert max(po_lambda.values()) == pytest.approx(.0490, abs=2e-4)
    k = np.linspace(0, 1, 41)
    assert D(*np.meshgrid(k, k, k), .44).max() <= .0491
