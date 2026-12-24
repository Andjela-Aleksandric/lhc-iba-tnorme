"""Independent checks for the direct n-ary LHC atom formula and input domain."""
import numpy as np
import pytest

from n_arno import (atoms, nary_lhc, nary_lhc_atoms_closed_form,\n                    nary_assoc, nary_pw, nary_wd)


def explicit_lhc_atom(X, mask, lam):
    n = X.shape[0]
    selected = [i for i in range(n) if (mask >> i) & 1]
    complement = [i for i in range(n) if not ((mask >> i) & 1)]
    if selected:
        min_selected = X[selected].min(axis=0)
        product_selected = X[selected].prod(axis=0)
    else:
        min_selected = np.ones(X.shape[1])
        product_selected = np.ones(X.shape[1])
    if complement:
        max_complement = X[complement].max(axis=0)
        product_complement = (1.0 - X[complement]).prod(axis=0)
    else:
        max_complement = np.zeros(X.shape[1])
        product_complement = np.ones(X.shape[1])
    return ((1.0-lam) * np.maximum(min_selected-max_complement, 0.0)
            + lam * product_selected * product_complement)


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5, 6])
@pytest.mark.parametrize("lam", [0.0, 0.2, 0.5, 0.8, 1.0])
def test_all_lhc_atoms_match_independent_closed_form(n, lam):
    rng = np.random.default_rng(20261224 + n)
    X = rng.random((n, 257))
    calculated = atoms(nary_lhc(lam), X)
    closed_form = nary_lhc_atoms_closed_form(X, lam)
    expected = np.vstack([explicit_lhc_atom(X, mask, lam)
                          for mask in range(2**n)])
    assert np.allclose(calculated, closed_form, atol=2e-12, rtol=0)
    assert np.allclose(calculated, expected, atol=2e-12, rtol=0)
    assert calculated.min() >= -2e-12
    assert np.allclose(calculated.sum(axis=0), 1.0, atol=2e-12, rtol=0)


@pytest.mark.parametrize("bad", [-1.0, 1.00001, np.nan, np.inf, -np.inf])
def test_nary_lhc_rejects_invalid_parameter(bad):
    with pytest.raises(ValueError):
        nary_lhc(bad)


@pytest.mark.parametrize("bad", [
    np.array([0.2, 0.3]),
    np.array([[0.2, np.nan]]),
    np.array([[-0.01], [0.5]]),
    np.array([[0.2], [1.01]]),
])
def test_atoms_reject_invalid_input(bad):
    with pytest.raises(ValueError):
        atoms(nary_lhc(0.5), bad)



@pytest.mark.parametrize("operator", [
    nary_lhc(0.5),
    nary_pw(0.5),
    nary_wd(0.5),
    nary_assoc(lambda x, y, p: x*y, None),
])
@pytest.mark.parametrize("bad", [
    np.array([0.2, 0.3]),
    np.array([[0.2, np.nan]]),
    np.array([[-0.01], [0.5]]),
    np.array([[0.2], [1.01]]),
])
def test_all_public_nary_operators_reject_invalid_input(operator, bad):
    with pytest.raises(ValueError):
        operator(bad)


@pytest.mark.parametrize("factory", [nary_pw, nary_wd])
@pytest.mark.parametrize("bad", [-1.0, 1.00001, np.nan, np.inf, -np.inf])
def test_other_direct_nary_mixtures_reject_invalid_parameters(factory, bad):
    with pytest.raises(ValueError):
        factory(bad)
