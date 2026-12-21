"""Testovi za kod istrazivanja (repozitorijum lhc-iba-tnorme).

Pokretanje iz korena repozitorijuma:  python -m pytest -q
Referentne vrednosti su izvedene nezavisno od koda koji se testira (mpmath, zatvoreni oblici, tacni razlomci).
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fractions import Fraction as Fr
from itertools import product
import numpy as np, pytest
from mpmath import mp, mpf, log, exp
import tnorme as tn
from tnorme import FAM, TM, TP, TL, TD
from n_arno import atoms, nary_assoc, nary_lhc, nary_pw
import poredjenje as por
import granice
mp.dps = 50
RNG = np.random.default_rng(11)
X, Y, Z = RNG.random((3, 4000))
PAR = {"Schweizer-Sklar": [-50, -2, -.5, -1e-6, 1e-6, .3, .5, 1, 3], "Hamacher": [0, .3, 1, 1.5, 2, 10],
       "Frank": [1e-20, .1, .999999, 1.000001, 1.5, 30, 1e9], "Yager": [.5, 1, 1.7, 5, 60], "Dombi": [.4, 1, 3, 40],
       "Sugeno-Weber": [-.9, 0, 1, 50, 1e6], "Aczel-Alsina": [.4, 1, 2, 30], "Mayor-Torrens": [.1, .5, .9, 1]}
SVI = [(f, p) for f in FAM for p in PAR[f]]

def ref(f, x, y, p):                       # definicije Klement, Mesiar, Pap (2000), visoka preciznost
    x, y, p = mpf(float(x)), mpf(float(y)), mpf(p)
    if f == "Schweizer-Sklar": return x*y if p == 0 else max(x**p + y**p - 1, mpf(0))**(1/p)
    if f == "Hamacher": return x*y/(p + (1-p)*(x+y-x*y))
    if f == "Frank": return x*y if p == 1 else log(1 + (p**x-1)*(p**y-1)/(p-1))/log(p)
    if f == "Yager": return max(1 - ((1-x)**p + (1-y)**p)**(1/p), mpf(0))
    if f == "Dombi": return 1/(1 + (((1-x)/x)**p + ((1-y)/y)**p)**(1/p))
    if f == "Sugeno-Weber": return max((x+y-1+p*x*y)/(1+p), mpf(0))
    if f == "Aczel-Alsina": return exp(-((-log(x))**p + (-log(y))**p)**(1/p))
    return max(x+y-p, mpf(0)) if x <= p and y <= p else min(x, y)

@pytest.mark.parametrize("f,p", SVI)
def test_formula_prema_definiciji(f, p):
    T = FAM[f]["f"](X[:150], Y[:150], p)
    R = np.array([float(ref(f, a, b, p)) for a, b in zip(X[:150], Y[:150])])
    # 1/p kod negativnog i malog parametra pojacava gresku zaokruzivanja, zato 1e-9
    assert np.abs(T - R).max() < 1e-9

@pytest.mark.parametrize("f,p", SVI)
def test_t1_do_t4(f, p):
    T = lambda a, b: FAM[f]["f"](a, b, p)
    assert np.allclose(T(X, Y), T(Y, X), atol=1e-12)
    assert np.abs(T(T(X, Y), Z) - T(X, T(Y, Z))).max() < 1e-8
    assert (T(np.minimum(X + .01, 1), Y) - T(X, Y)).min() > -1e-10
    assert np.allclose(T(X, np.ones_like(X)), X, atol=1e-9)
    assert np.allclose(T(X, np.zeros_like(X)), 0, atol=1e-12)
    for a, b, c in ((1., 1., 1.), (0., 0., 0.), (0., 1., 0.)):
        assert T(np.array([a]), np.array([b]))[0] == pytest.approx(c, abs=1e-12)

@pytest.mark.parametrize("f", list(FAM))
def test_granicni_clanovi(f):
    OSN = {"M": TM, "P": TP, "W": TL, "D": TD}
    for k, p in FAM[f]["special"].items():
        assert np.allclose(FAM[f]["f"](X, Y, p), OSN[k](X, Y), atol=1e-12), k

def test_konjunktivnost_zatvoreni_oblici():
    for F, a in ((TM, 1), (TP, 1.25), (TL, 1.5)):
        assert por.andness(lambda x, y, p: F(x, y), None) == pytest.approx(a, abs=1e-6)
    for l in (.25, .5, .75):
        assert por.andness(tn.lhc, l) == pytest.approx(1 + l/4, abs=1e-6)
        assert por.andness(tn.mayor_torrens, l) == pytest.approx(1 + l**3/2, abs=1e-5)

@pytest.mark.parametrize("f", list(FAM))
def test_uskladjivanje(f):
    p = por.param_for_alpha(f, 1.4)
    if p is not None:
        assert por.andness(FAM[f]["f"], p) == pytest.approx(1.4, abs=1e-6)

@pytest.mark.parametrize("n", [2, 3, 4, 5])
def test_atomi_direktnim_sabiranjem(n):
    P = RNG.random((n, 50)); T = nary_assoc(tn.frank, 1.5); A = atoms(T, P)
    for m in range(2 ** n):
        r = 0
        for K in range(2 ** n):
            if K & m == m:
                Q = np.where(np.array([K >> i & 1 for i in range(n)])[:, None] == 1, P, 1.0)
                r = r + (-1) ** bin(K ^ m).count("1") * T(Q)
        assert np.allclose(A[m], r, atol=1e-12)
    assert np.allclose(A.sum(0), 1, atol=1e-12)

@pytest.mark.parametrize("n", [2, 3, 4, 5, 6])
def test_lhc_nenegativan_i_verovatnoca(n):
    P = RNG.random((n, 5000))
    for l in (0, .3, 1):
        assert atoms(nary_lhc(l), P).min() > -1e-12

def test_lhc_defekt_tacno():
    l = Fr(1, 2); H = lambda a, b: (1-l)*min(a, b) + l*a*b
    a, b, c = Fr(1, 4), Fr(1, 2), Fr(1, 2)
    assert abs(H(H(a, b), c) - H(a, H(b, c))) == Fr(1, 32)

def test_mesavina_p_w():
    for t in (.1, .5, 1.):
        e = t/4
        assert atoms(nary_pw(t), np.array([[1-e], [1-e], [1.5*e]]))[0, 0] <= -t*t/16 + 1e-15

# ----- UGCD: tabela uslova t1 do t5 -----
R_TC = -0.7201
def pm(r):
    def f(x, y):
        with np.errstate(all="ignore"):
            v = ((x**r + y**r)/2)**(1/r)
        return np.where((x == 0) | (y == 0), 0., v)
    return f
def dual(F): return lambda x, y: 1 - F(1-x, 1-y)
cc = TD; cp = TP; c_ = TM; ar = lambda x, y: (x+y)/2
hhc = lambda x, y: (x*y)**1.6; lh = lambda x, y: .5*TM(x, y) + .5*x*y
hc, tc = pm(-2.), pm(R_TC); sc = lambda x, y: .5*ar(x, y) + .5*tc(x, y)
UGCD = dict(CC=cc, HHC=hhc, CP=cp, LHC=lh, C=c_, HC=hc, TC=tc, SC=sc, A=ar, SD=dual(sc), TD=dual(tc), HD=dual(hc),
            D=dual(c_), LHD=dual(lh), DP=dual(cp), HHD=dual(hhc), DD=dual(cc))
OCEK = {"t1": set(UGCD), "t2": {"CC", "CP", "C", "D", "DP", "DD"}, "t3": set(UGCD),
        "t4": {"CC", "CP", "LHC", "C"}, "t5": {"CP", "LHC", "C"}}

def test_ugcd_tabela():
    g = np.arange(17)/16                    # binarni razlomci: 1-(1-x) je tacno
    a, b, c = (q.ravel() for q in np.meshgrid(g, g, g)); nad = {k: set() for k in OCEK}
    for ime, F in UGCD.items():
        eps = 1e-9
        if np.allclose(F(a, b), F(b, a), atol=eps): nad["t1"].add(ime)
        if np.abs(F(F(a, b), c) - F(a, F(b, c))).max() < eps: nad["t2"].add(ime)
        M = F(*np.meshgrid(g, g))
        if min(np.diff(M, axis=0).min(), np.diff(M, axis=1).min()) > -eps: nad["t3"].add(ime)
        if np.abs(F(g, np.ones_like(g)) - g).max() < eps: nad["t4"].add(ime)
        q = F(a, b)
        if min(q.min(), (a-q).min(), (b-q).min(), (1-a-b+q).min()) > -eps: nad["t5"].add(ime)
    assert nad == OCEK

# ----- granice za n atributa -----
KOREN = {3: 1.0, 4: 0.2679491924, 5: 0.1010205144, 6: 0.0430962880, 7: 0.0195242430}

def test_koreni_granica():
    for n, r in KOREN.items():
        assert granice.R[n] == pytest.approx(r, abs=1e-9)
    assert granice.R[4] == pytest.approx(2 - 3**.5, abs=1e-15)

def prazan(psi, n, h): return sum((-1)**j * mp.binomial(n, j) * psi(j*h) for j in range(n+1))

@pytest.mark.parametrize("n", [3, 4, 5, 6])
def test_granica_frank_ss_hamaher(n):
    h = mpf("1e-5")
    frank = lambda s: (lambda t: log(1 + (s-1)*exp(-t))/log(s))
    ham = lambda p: (lambda t: p/(exp(t) + p - 1))
    ss = lambda p: (lambda t: max(1 - p*t, mpf(0))**(1/p))
    # u okolini jedinice odlucuje znak izvoda reda n
    for psi, g in ((lambda q: frank(1+q), mpf(KOREN[n])), (lambda q: ham(1+q), mpf(KOREN[n+1]))):
        assert prazan(psi(g*mpf("0.99")), n, h) > 0 > prazan(psi(g*mpf("1.01")), n, h)
    P = np.concatenate([RNG.random((n, 20000)), np.tile(np.linspace(.001, .999, 999), (n, 1))], 1)
    assert atoms(nary_assoc(tn.schweizer_sklar, 1/(n-1)), P).min() > -1e-10
    assert atoms(nary_assoc(tn.schweizer_sklar, 1/(n-1) + .02), P).min() < -1e-8

def test_sugeno_veber_n3_nedopustiv_za_svako_konacno():
    """Prazan atom u tacki psi(1-h), psi(h), psi(h) je negativan, pa granica 1,251 nije tacna."""
    for l in (10., 800., 5000.):
        L = np.log1p(l); h = 1/(2*L*(1+l)); psi = lambda t: np.expm1((1-t)*L)/l
        x = np.array([[psi(1-h)], [psi(h)], [psi(h)]])
        assert atoms(nary_assoc(tn.sugeno_weber, l), x)[0, 0] < -1/(5*(1+l)**2)

def test_jager_major_torens_n3_tacna_granica():
    l0 = np.log(2)/np.log(1.5)
    f = lambda l: atoms(nary_assoc(tn.yager, l), np.full((3, 1), 1 - .5**(1/l)))[0, 0]
    assert f(l0*1.0001) > 0 > f(l0*.9999)
    g = lambda l: atoms(nary_assoc(tn.mayor_torrens, l), np.full((3, 1), l/2))[0, 0]
    assert g(2/3 - 1e-6) > 0 > g(2/3 + 1e-6)

def test_odsecanje_najveca_promena_je_N():
    """Svih 256 izraza za n = 3, obe varijante."""
    A = atoms(nary_assoc(tn.frank, 50.), RNG.random((3, 300)))
    N = np.maximum(-A, 0).sum(0); Ap = np.maximum(A, 0); B = Ap/Ap.sum(0)
    I = np.array(list(product((0, 1), repeat=8)))
    for V in (Ap, B):
        assert np.allclose(np.abs(I @ (V - A)).max(0), N, atol=1e-12)
