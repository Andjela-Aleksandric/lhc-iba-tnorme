import numpy as np
from tnorme import *
from n_arno import atoms, nary_lhc, nary_pw


def main():
    # 1. Pragovi za binarni t5 (T >= W): gusta mreza sa pojacanjem uz ugao (1,1)
    g = 1 - np.logspace(-6, 0, 1500)[::-1]
    g = np.unique(np.concatenate([g, np.linspace(0, 1, 1501)]))
    X, Y = np.meshgrid(g, g); X, Y = X.ravel(), Y.ravel(); W = TL(X, Y)
    ok = lambda f, p: (f(X, Y, p) - W).min() >= -1e-12
    def bis(f, lo, hi, good_lo):
        for _ in range(60):
            m = (lo + hi) / 2
            if ok(f, m) == good_lo: lo = m
            else: hi = m
        return (lo + hi) / 2
    print("prag Hamacher  :", round(bis(hamacher, 1, 50, True), 6))
    print("prag Dombi     :", round(bis(dombi, 0.01, 1.5, False), 6))
    print("prag Aczel-Als.:", round(bis(aczel_alsina, 0.01, 1.5, False), 6))

    # 2. Zatvoreni oblik atoma minimuma, n = 4, 20 000 tacaka
    rng = np.random.default_rng(5); n = 4; Z = rng.random((n, 20000))
    A = atoms(lambda Z: Z.min(0), Z); err = 0.0
    for m in range(2 ** n):
        S = [i for i in range(n) if m >> i & 1]; C = [i for i in range(n) if not m >> i & 1]
        mn = Z[S].min(0) if S else np.ones(Z.shape[1]); mx = Z[C].max(0) if C else np.zeros(Z.shape[1])
        err = max(err, np.abs(A[m] - np.maximum(mn - mx, 0)).max())
    print("najveca greska zatvorenog oblika:", err)

    # 2b. Zatvoreni oblik svih atoma n-arnog LHC (Stav 4), iste tacke
    errL = 0.0
    for l in (0.2, 0.5, 0.8):
        AL = atoms(nary_lhc(l), Z)
        for m in range(2 ** n):
            S = [i for i in range(n) if m >> i & 1]; C = [i for i in range(n) if not m >> i & 1]
            mn = Z[S].min(0) if S else np.ones(Z.shape[1]); mx = Z[C].max(0) if C else np.zeros(Z.shape[1])
            pr = np.prod(Z[S], 0) * np.prod(1 - Z[C], 0)
            errL = max(errL, np.abs(AL[m] - ((1 - l) * np.maximum(mn - mx, 0) + l * pr)).max())
    print("najveca greska zatvorenog oblika LHC (lambda = 0,2 0,5 0,8):", errL)

    # 3. n-arni LHC, slucajne tacke
    rng = np.random.default_rng(1)
    for n in (3, 4, 5, 6):
        Z = rng.random((n, 100000))
        print(f"n={n} najmanji atom LHC:", min(atoms(nary_lhc(l), Z).min() for l in (0.2, 0.5, 0.8)))

    # 4. Defekt asocijativnosti LHC na mrezi koraka 0,01
    gg = np.linspace(0, 1, 101); a, b, c = np.meshgrid(gg, gg, gg, indexing='ij')
    for l in (0.25, 0.5, 0.75):
        dd = np.abs(lhc(lhc(a, b, l), c, l) - lhc(a, lhc(b, c, l), l)).max()
        print(f"lambda={l} max defekt {dd:.4f}, u (1/4,1/2,1/2): {l*(1-l)/8:.6f}")

    # 5. Kontraprimer za mesavinu P i W
    for mu in (0.1, 0.01, 0.001):
        e = mu / 4; x = np.array([[1 - e], [1 - e], [1.5 * e]])
        print(f"mu={mu} atom(prazan) = {atoms(nary_pw(mu), x)[0,0]:.4e}")

if __name__ == "__main__":
    main()
