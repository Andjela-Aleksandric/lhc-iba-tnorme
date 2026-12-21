"""Dijagonalni test: d_k = T^{(k)}(x,...,x). Atomi u tacki (x,...,x) sa n atributa su
(-Delta)^{n-s} d_s, s = 0..n. Trazi se najmanje n za koje je neki atom negativan."""
import numpy as np, pandas as pd
from tnorme import *
from poredjenje import param_for_alpha, INTERVALI, OVDE
from math import comb
xs = np.linspace(0.001, 0.999, 999)
def first_fail(f, p, nmax=12):
    d = [np.ones_like(xs), xs.copy()]
    for k in range(2, nmax + 1):
        d.append(f(d[-1], xs, p))
    D = np.array(d)
    for n in range(2, nmax + 1):
        for s in range(0, n + 1):
            m = n - s
            a = sum((-1) ** j * comb(m, j) * D[s + j] for j in range(m + 1))
            if a.min() < -1e-13 * 2 ** m:
                return n, float(xs[np.argmin(a)])
    return None, None

if __name__ == "__main__":
    rows = []
    for iv in ("M-P", "P-W"):
        I = INTERVALI[iv]
        for t in [0.05, 0.1, 0.25, 0.5, 0.75, 1.0]:
            a = I["a0"] + t * (I["a1"] - I["a0"])
            for fam in FAM:
                p = param_for_alpha(fam, a)
                if p is None: continue
                n, x = first_fail(FAM[fam]["f"], p)
                rows.append(dict(interval=iv, t=t, familija=fam, parametar=p, prvo_n=n, x=x))
    df = pd.DataFrame(rows); df.to_csv(OVDE / "dijagonalni_test.csv", index=False)
    print(df.pivot(index=["interval","t"], columns="familija", values="prvo_n").to_string())
