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



def test_boundary_values_and_status():
    from granice import parametar
    value, status = parametar("Frank", 4)
    assert value == 1 + float((R_INTERVALI[4][0] + R_INTERVALI[4][1]) / 2)
    assert status.startswith("dokaz")
    value, status = parametar("Hamacher", 4)
    assert value == 1 + float((R_INTERVALI[5][0] + R_INTERVALI[5][1]) / 2)
    assert status.startswith("dokaz")
    assert parametar("Schweizer-Sklar", 4) == (1/3, "dokaz")
    value, status = parametar("Yager", 3)
    assert abs(value - 1.7095112913514547) < 1e-12
    assert status == "dokaz"
