"""Slike iz sacuvanih CSV tabela. Pokretanje: python -m experiments.hiperkonjunkcija.slike [folder]"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter

from experiments.hiperkonjunkcija import operatori as op

OVDE = Path(__file__).parent
BOJA = {"Schweizer-Sklar": "#2a78d6", "Aczel-Alsina": "#1baf7a", "Dombi": "#eda100", "Frank": "#008300",
        "Hamacher": "#4a3aa7", "GL": "#191919"}
IME = {"Schweizer-Sklar": "Швајцер-Склар", "Aczel-Alsina": "Ацел-Алсина", "Dombi": "Домби", "Frank": "Франк",
       "Hamacher": "Хамахер", "GL": "GL оператор"}
ZNAK = {"Schweizer-Sklar": "o", "Aczel-Alsina": "s", "Dombi": "^", "Frank": "D", "Hamacher": "v", "GL": "o"}
plt.rcParams.update({"font.family": "serif", "font.serif": ["Liberation Serif", "Times New Roman", "DejaVu Serif"],
                     "font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#c2c2c2",
                     "axes.grid": True, "grid.color": "#e7e7e7", "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "xtick.color": "#444444", "ytick.color": "#444444", "legend.frameon": False,
                     "mathtext.fontset": "stix", "savefig.dpi": 220})
zarez = FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",").replace("-", "−"))


def sacuvaj(fig, folder, ime):
    fig.tight_layout()
    fig.savefig(folder / ime, facecolor="white", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def opsezi(folder):
    n = np.arange(2, 11)
    P, W, D = (np.array([f(k) for k in n]) for f in (op.itost_proizvoda, op.itost_lukasijevica, lambda k: k / (k - 1)))
    fig, ax = plt.subplots(figsize=(6.3, 3.7))
    ax.fill_between(n, 1, P, color="#cce3fd", lw=0)
    ax.fill_between(n, P, D, color="#f0f0f0", lw=0)
    for y, t, b, z in ((D, "драстична конјункција", "#191919", "^"), (W, "Лукашијевичева t-норма", "#4a3aa7", "s"),
                       (P, "производ", "#2a78d6", "o")):
        ax.plot(n, y, z + "-", color=b, lw=1.8, ms=5, label=t)
    ax.axhline(1, color="#191919", lw=1.2)
    ax.text(2.08, 1.02, "минимум", fontsize=10)
    ax.text(3.15, 1.08, "ниска хиперконјункција", fontsize=10)
    ax.annotate("висока хиперконјункција", (2.55, 1.55), (4.1, 1.55), fontsize=10, va="center",
                arrowprops=dict(arrowstyle="-", color="#666666", lw=0.8))
    ax.set(xlabel="Број улаза n", ylabel="Итост α", xlim=(2, 10), ylim=(0.97, 2.03))
    ax.yaxis.set_major_formatter(zarez)
    ax.legend(loc="upper right")
    sacuvaj(fig, folder, "opsezi_itosti.png")


def konture(folder, alfa=1.38):
    k = np.linspace(0.0025, 0.9975, 260)
    A, B = np.meshgrid(k, k)
    Z = np.c_[A.ravel(), B.ravel()]
    X = op.tacke(2, 16)
    fig, axs = plt.subplots(1, 3, figsize=(6.7, 2.95), sharey=True)
    T = {"GL": op.gl(alfa, Z)}
    for ime in ("Aczel-Alsina", "Schweizer-Sklar"):
        T[ime] = op.FAMILIJE[ime][0](op.uskladi(ime, op.sr_za_itost(alfa, 2), X)[0], Z)
    for ax, (ime, v) in zip(axs, T.items()):
        c = ax.contour(A, B, v.reshape(A.shape), levels=np.round(np.arange(0.1, 1, 0.2), 1), colors="#2a78d6", linewidths=1.4)
        d = np.array([v.reshape(A.shape)[i, i] for i in range(len(k))])
        mesta = [(k[i], k[i]) for i in (np.abs(d - q).argmin() for q in c.levels)]
        ax.clabel(c, manual=mesta, fmt=lambda q: f"{q:.1f}".replace(".", ","), fontsize=8, colors="#191919")
        ax.set_title(IME[ime], fontsize=11)
        ax.set(xlabel="$x_1$", aspect="equal", xticks=[0, .5, 1], yticks=[0, .5, 1])
        ax.xaxis.set_major_formatter(zarez); ax.yaxis.set_major_formatter(zarez)
    axs[0].set_ylabel("$x_2$")
    sacuvaj(fig, folder, "konture.png")


def linije(folder, d, opseg, kolona, familije, ylabel, ime_slike):
    fig, ax = plt.subplots(figsize=(6.3, 3.5))
    for f in familije:
        z = d[(d.opseg == opseg) & (d.familija == f)]
        ax.plot(z.n, z[kolona], ZNAK[f] + "-", color=BOJA[f], lw=1.8, ms=5.5, mec="white", mew=0.7, label=IME[f])
    ax.set(xlabel="Број улаза n", ylabel=ylabel, xticks=range(2, 11))
    ax.set_ylim(bottom=0)
    ax.yaxis.set_major_formatter(zarez)
    ax.legend(ncols=2)
    sacuvaj(fig, folder, ime_slike)


def granica(folder):
    d = pd.read_csv(OVDE / "poredjenje_po_itosti.csv").dropna()
    n = np.arange(2, 11)
    fig, ax = plt.subplots(figsize=(6.3, 3.5))
    ax.plot(n, 1 / (n + 1), "-", color="#191919", lw=1.8, label="граница 1/(n + 1)")
    ax.plot(n, d.groupby("n").srednja.max(), "o-", color="#2a78d6", lw=1.8, ms=5.5, label="највеће средње растојање, свих осам фамилија")
    z = d[d.familija.isin(["Schweizer-Sklar", "Aczel-Alsina", "Frank"])]
    ax.plot(n, z.groupby("n").srednja.max(), "s-", color="#1baf7a", lw=1.8, ms=5.5,
            label="највеће средње растојање, Франк,\nШвајцер-Склар и Ацел-Алсина")
    ax.set(xlabel="Број улаза n", ylabel="Средње растојање", xticks=range(2, 11), ylim=(0, 0.35))
    ax.yaxis.set_major_formatter(zarez)
    ax.legend()
    sacuvaj(fig, folder, "granica_rastojanja.png")


def najmanji(folder):
    d = pd.read_csv(OVDE / "najmanji_atom_n3.csv")
    fig, ax = plt.subplots(figsize=(6.3, 3.5))
    for f in ("GL", "Aczel-Alsina", "Schweizer-Sklar"):
        z = d[d.operator == f]
        ax.plot(z.itost, z.najmanji_atom, color=BOJA[f], lw=2, label=IME[f], ls={"GL": "-", "Aczel-Alsina": "--"}.get(f, "-."))
    for x, t, h in ((1.25, "итост производа", "right"), (1.3484, "граница\nШвајцер-Склара", "left")):
        ax.axvline(x, color="#999999", lw=1, ls=":")
        ax.text(x - 0.004 if h == "right" else x + 0.004, 0.02, t, fontsize=9, ha=h, va="bottom")
    ax.set(xlabel="Итост α", ylabel="Најмања вредност атома", xlim=(1.1, 1.41), ylim=(-0.45, 0.09))
    ax.xaxis.set_major_formatter(zarez); ax.yaxis.set_major_formatter(zarez)
    ax.legend(loc="lower left")
    sacuvaj(fig, folder, "najmanji_atom.png")


def dopustivi_deo(folder):
    d = pd.read_csv(OVDE / "najveca_dopustiva_itost.csv")
    fig, ax = plt.subplots(figsize=(6.3, 3.5))
    for i, f in enumerate(("Schweizer-Sklar", "Frank", "Hamacher")):
        z = d[d.familija == f]
        ax.bar(z.n + (i - 1) * 0.27, z.deo_opsega_proc, 0.24, color=BOJA[f], label=IME[f])
    ax.set(xlabel="Број улаза n", ylabel="Допустиви део опсега (%)", xticks=range(2, 11), ylim=(0, 105))
    ax.grid(axis="x", visible=False)
    ax.legend(loc="upper right")
    sacuvaj(fig, folder, "dopustivi_deo.png")


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else OVDE / "slike"
    folder.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(OVDE / "poredjenje.csv")
    opsezi(folder)
    konture(folder)
    linije(folder, d, "niska", "srednja", ("Frank", "Schweizer-Sklar", "Aczel-Alsina", "Dombi"),
           "Средња апсолутна разлика", "rastojanje_niska.png")
    linije(folder, d, "visoka", "relativna_proc", ("Aczel-Alsina", "Hamacher", "Frank", "Schweizer-Sklar"),
           "Релативна разлика (%)", "rastojanje_visoka.png")
    granica(folder)
    najmanji(folder)
    dopustivi_deo(folder)
