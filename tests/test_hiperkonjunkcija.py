"""Provere tvrdnji o GL hiperkonjunkciji i t-normama pri istoj n-arnoj itosti (docs/MATHEMATICAL_SCOPE.md, odeljak 7)."""
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import tnorme as tn
from experiments.hiperkonjunkcija import operatori as op
from experiments.hiperkonjunkcija.dopustivost import atomi, gl_iz_n, na_nizu, svedok_ss
from granice import parametar
from n_arno import atoms, nary_assoc, nary_lhc

OVDE = Path(__file__).parents[1] / "experiments" / "hiperkonjunkcija"
CLANOVI = [("Frank", 5.0), ("Frank", 0.2), ("Schweizer-Sklar", 0.4), ("Schweizer-Sklar", -2.0), ("Hamacher", 0.3),
           ("Hamacher", 1.8), ("Aczel-Alsina", 1.7), ("Aczel-Alsina", 0.7), ("Dombi", 1.4), ("Yager", 2.2),
           ("Sugeno-Weber", 3.0), ("Mayor-Torrens", 0.6)]


@pytest.mark.parametrize("ime,p", CLANOVI)
@pytest.mark.parametrize("n", [2, 4])
def test_zatvoreni_oblik_jednak_iteraciji(ime, p, n):
    X = op.tacke(n, 9)
    q = math.log(p) if ime == "Frank" else p
    assert op.FAMILIJE[ime][0](q, X) == pytest.approx(nary_assoc(tn.FAM[ime]["f"], p)(X.T), abs=1e-7)


@pytest.mark.parametrize("n", range(2, 11))
def test_itosti_osnovnih_operatora(n):
    X = op.tacke(n, 16)
    assert op.itost(1 / (n + 1), n) == pytest.approx(1)
    assert op.itost(X.min(1).mean(), n) == pytest.approx(1, abs=2e-3)
    assert op.itost_proizvoda(n) == pytest.approx((n * 2 ** n - n - 1) / ((n - 1) * 2 ** n))
    assert op.itost(np.maximum(0, X.sum(1) - n + 1).mean(), n) == pytest.approx(op.itost_lukasijevica(n), abs=2e-3)


@pytest.mark.parametrize("n", range(2, 8))
@pytest.mark.parametrize("udeo", [0.3, 0.8, 1.3, 1.8])
def test_gl_ima_trazenu_itost(n, udeo):
    aP, aW = op.itost_proizvoda(n), op.itost_lukasijevica(n)
    alfa = 1 + udeo * (aP - 1) if udeo < 1 else aP + (udeo - 1) * (aW - aP)
    assert op.itost(op.gl(alfa, op.tacke(n, 16)).mean(), n) == pytest.approx(alfa, abs=2e-3)


def test_granica_srednjeg_rastojanja():
    """E|A-B| <= 2 min(m, 1/(n+1)-m) za sve uskladjene clanove u izvestaju."""
    d = pd.read_csv(OVDE / "poredjenje_po_itosti.csv").dropna()
    m = op.sr_za_itost(d.itost, d.n)
    assert (d.srednja <= 2 * np.minimum(m, 1 / (d.n + 1) - m) + 1e-4).all()
    assert (d.srednja < 1 / (d.n + 1)).all()


@pytest.mark.parametrize("n", range(2, 7))
def test_gl_do_proizvoda_ima_nenegativne_atome(n):
    X = np.random.default_rng(n).random((n, 3000))
    for lam in (0.0, 0.3, 0.7, 1.0):
        assert atoms(nary_lhc(lam), X).min() > -1e-12


@pytest.mark.parametrize("n", range(2, 9))
@pytest.mark.parametrize("x", [0.2, 0.5, 0.9])
def test_gl_iznad_proizvoda_ima_negativan_atom(n, x):
    alfa = (op.itost_proizvoda(n) + op.itost_lukasijevica(n)) / 2
    c = op.eksponent(alfa, n)
    assert c > 1
    assert atomi(gl_iz_n(alfa, n), [x] + [1.0] * (n - 1))[0] == pytest.approx(x ** c - x, abs=1e-12)


@pytest.mark.parametrize("n", range(2, 9))
def test_svajcer_sklar_sa_obe_strane_granice(n):
    g = 1 / (n - 1)
    assert abs(svedok_ss(n, g * (1 - 1e-12))) < 1e-9
    assert svedok_ss(n, 1.05 * g) < 0


@pytest.mark.parametrize("n", range(3, 11))
def test_svajcer_sklar_poseban_slucaj(n):
    t = (1 / n + 1 / (n - 1)) / 2
    E = sum((-1) ** k * math.comb(n, k) * max(0.0, 1 - k * t) ** (n - 2) for k in range(n + 1))
    assert E == pytest.approx(-(n * t - 1) ** (n - 2), rel=1e-4)


@pytest.mark.parametrize("lam", [0.5, 0.7, 0.9, 0.97])
def test_acel_alsina_iznad_proizvoda(lam):
    t = 1e-3 if lam < 0.95 else 1e-4
    a = atomi(na_nizu(op.aczel_alsina, lam), [math.exp(-t)] * 2)[0]
    assert a == pytest.approx(1 - 2 * math.exp(-t) + math.exp(-2 ** (1 / lam) * t), abs=1e-12)
    assert a < 0


def test_najveca_dopustiva_itost():
    d = pd.read_csv(OVDE / "najveca_dopustiva_itost.csv")
    ss = d[d.familija == "Schweizer-Sklar"]
    assert list(ss.n) == list(range(2, 11))
    # Švajcer-Sklar dostize najvecu itost medju familijama sa Arhimedovim clanovima, za svako n iz tabele
    assert all(ss[ss.n == n].najveca_itost.item() >= g.najveca_itost.max() - 1e-9 for n, g in d.groupby("n"))
    assert np.allclose(ss.granica_parametra, [parametar("Schweizer-Sklar", n)[0] for n in ss.n])


def test_primer_iz_rada():
    d = pd.read_csv(OVDE / "primer_dva.csv")
    r = d[(d.operator == "GL") & (d.B == 1)].iloc[0]
    assert (r.A_i_B, r.nijedan, r.A_ili_B) == pytest.approx((0.435, -0.065, 1.065), abs=5e-4)
