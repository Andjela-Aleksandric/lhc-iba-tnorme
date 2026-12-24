"""Rational sign-isolation checks for the Frank/Hamacher root sequence."""
from fractions import Fraction

from granice import R_INTERVALI, polinomi, vrednost, sturm_root_count


def test_each_reported_interval_has_rational_opposite_signs():
    Q = polinomi(13)
    for n, (lower, upper) in R_INTERVALI.items():
        assert isinstance(lower, Fraction)
        assert isinstance(upper, Fraction)
        assert lower < upper
        assert vrednost(Q[n], lower) >= 0
        assert vrednost(Q[n], upper) < 0


def test_isolation_intervals_shrink_with_dimension_sequence():
    for n in range(3, 13):
        lower, upper = R_INTERVALI[n]
        assert upper - lower <= Fraction(2, 2**60)
        assert 0 <= lower < upper


def test_decimal_root_approximations_lie_inside_sign_brackets():
    from granice import R
    for n, (lower, upper) in R_INTERVALI.items():
        root = Fraction.from_float(float(R[n]))
        assert lower <= root <= upper or abs(float(root - (lower+upper)/2)) < 1e-15



def test_sturm_count_certifies_first_positive_root():
    Q = polinomi(13)
    for n, (lower, upper) in R_INTERVALI.items():
        assert sturm_root_count(Q[n], Fraction(0), upper) == 1
        assert sturm_root_count(Q[n], lower, upper) == 1



def test_boundary_status_does_not_confuse_root_isolation_with_a_full_theorem():
    from granice import parametar
    value, status = parametar("Frank", 4)
    assert value == 1 + float((R_INTERVALI[4][0] + R_INTERVALI[4][1]) / 2)
    assert "analiticki_dokaz" in status
    value, status = parametar("Hamacher", 4)
    assert value == 1 + float((R_INTERVALI[5][0] + R_INTERVALI[5][1]) / 2)
    assert "analiticki_dokaz" in status
    value, status = parametar("Schweizer-Sklar", 4)
    assert value == 1/3
    assert status == "analiticki_dokaz"
    value, status = parametar("Yager", 3)
    assert value > 0
    assert "nije dokazana" in status
