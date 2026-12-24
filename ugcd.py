"""Implementacije 17 UGCD operatora koji se analiziraju u IBA.

Definicije su centralizovane ovde da bi ih eksperimenti, testovi i rukopis
koristili iz istog izvora. Parametri familija HC/TC i HHC fiksirani su kao
deo analizirane UGCD kolekcije:
    HC: power mean r=-2
    TC: power mean r=-0.7201
    HHC: (x*y)^1.6

Klasifikacija uslova t1-t5 u testovima proverava se numericki na eksplicitnoj
mrezi i ne predstavlja sama po sebi dokaz univerzalnih svojstava na [0,1]^2.
"""
from __future__ import annotations

import numpy as np

from tnorme import TM, TP, TD

TC_POWER = -0.7201
HHC_EXPONENT = 1.6


def arithmetic_mean(x, y):
    return (np.asarray(x) + np.asarray(y)) / 2.0


def power_mean(r: float):
    """Symmetric power mean with the zero-boundary convention used in this study."""
    if not np.isfinite(r) or r == 0:
        raise ValueError("The studied power-mean parameter must be finite and non-zero.")

    def operator(x, y):
        x = np.asarray(x)
        y = np.asarray(y)
        with np.errstate(all="ignore"):
            value = ((np.power(x, r) + np.power(y, r)) / 2.0) ** (1.0 / r)
        return np.where((x == 0) | (y == 0), 0.0, value)

    return operator


def dual(operator):
    """Standard dual under the standard negation N(x)=1-x."""
    return lambda x, y: 1.0 - operator(1.0-np.asarray(x), 1.0-np.asarray(y))


CC = TD
CP = TP
C = TM
A = arithmetic_mean
HHC = lambda x, y: np.power(np.asarray(x)*np.asarray(y), HHC_EXPONENT)
LHC = lambda x, y: 0.5*TM(x, y) + 0.5*TP(x, y)
HC = power_mean(-2.0)
TC = power_mean(TC_POWER)
SC = lambda x, y: 0.5*A(x, y) + 0.5*TC(x, y)

UGCD = {
    "CC": CC,
    "HHC": HHC,
    "CP": CP,
    "LHC": LHC,
    "C": C,
    "HC": HC,
    "TC": TC,
    "SC": SC,
    "A": A,
    "SD": dual(SC),
    "TD": dual(TC),
    "HD": dual(HC),
    "D": dual(C),
    "LHD": dual(LHC),
    "DP": dual(CP),
    "HHD": dual(HHC),
    "DD": dual(CC),
}

UGCD_NAMES = tuple(UGCD)
