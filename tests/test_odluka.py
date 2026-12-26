from itertools import product

import numpy as np
import pytest

from experiments.atomi.sertifikat import atom_intervalno, izvod_log, ojlerov, tabela_korena, tabela_svedoka
from experiments.odluka.modeli import JEDNA, izraz, izraz_dogadjaji, presek, uzorak
from experiments.odluka.odluka import mere


def test_svedoci_su_strogo_negativni():
    d = tabela_svedoka()
    assert len(d) == 60 and d.sigurno_negativan.all()


def test_koreni_i_ojlerovi_polinomi():
    assert ojlerov(3) == [1, 4, 1] and ojlerov(4) == [1, 11, 11, 1]
    assert izvod_log(5) == [1, -11, 11, -1]
    d = tabela_korena(12)
    assert d[["izvod_je_ojlerov", "pozitivan_do_r", "nepozitivan_iza_r"]].all().all()


def test_interval_ne_potvrdjuje_dopustiv_parametar():
    assert not atom_intervalno("Frank", "0.5", [], ["0.3", "0.6"]).b < 0
    assert not atom_intervalno("Hamacher", "1", [], ["0.3", "0.6", "0.2"]).b < 0


@pytest.mark.parametrize("model", JEDNA)
def test_izraz_je_zbir_atoma(model):
    """Ukljucenje i iskljucenje daje isto sto i zbir atoma koji ispunjavaju izraz, i lezi u [0, 1]."""
    rng = np.random.default_rng(1)
    n, p = 5, rng.random((5, 50))
    R = np.full((n, n), 0.3) + 0.7 * np.eye(n)
    T = presek(model, p, R)
    f = lambda K: T(K) if K else np.ones(50)
    zbir = 0
    for a in product([0, 1], repeat=n):
        if all(a[:3]) and any(a[3:]):
            S, N = [i for i in range(n) if a[i]], [i for i in range(n) if not a[i]]
            zbir = zbir + sum((-1) ** sum(b) * f(tuple(S + [i for i, c in zip(N, b) if c]))
                              for b in product([0, 1], repeat=len(N)))
    v = izraz(T, range(3), range(3, 5))
    assert np.allclose(v, zbir, atol=1e-10)
    assert v.min() > -1e-10 and v.max() < 1 + 1e-10


def test_gausov_uzorak_i_izraz():
    from scipy.stats import norm, spearmanr
    R = np.array([[1, .6, -.3], [.6, 1, .1], [-.3, .1, 1]])
    Z = uzorak(R)
    assert np.abs(spearmanr(Z).statistic - R).max() < 0.005
    E = uzorak(np.eye(3)) <= norm.ppf([0.5, 0.4, 0.3])
    assert abs(izraz_dogadjaji(E, [0], [1, 2]).mean() - 0.5 * (1 - 0.6 * 0.7)) < 0.002


def test_mere():
    t = np.array([0.1, 0.5, 0.3])
    assert mere(t, t, 0.2) == (0, 100, 0, 100, 0)
    g, izbor, gubitak, parovi, pogresno = mere(np.array([0.1, 0.3, 0.5]), t, 0.2)
    assert izbor == 0 and gubitak == pytest.approx(20) and parovi == pytest.approx(200 / 3) and pogresno == 0
