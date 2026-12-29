"""Draws the three figures of the article in the folder figures/. Usage: python3 figures.py"""
import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "programs"))
from nonlocal_wave import Kernel, exact, local, measure

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.titlelocation": "left", "legend.fontsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 400, "mathtext.fontset": "cm"})
BLUE, RUST, DARK, GREY = "#0072B2", "#B84A00", "#3B3B3B", "#6B6B6B"
amplitude = lambda t, u, k, times: [measure(t, u, k.w, s)[1] for s in times]


def save(fig, name):
    fig.savefig(os.path.join(HERE, "figures", name)); plt.close(fig); print(name, flush=True)


def figure_gain():
    """Figure 1: exact amplitude, flow equation, and series (6.18) at orders one and two."""
    k = Kernel("negative", 1.4, .5); a = .4; t, u = exact(k, a, 3000); T = np.linspace(0, 3000, 1500); X = k.Gamma*a**4*T; P = np.linspace(85, 2900, 12)
    fig, x = plt.subplots(figsize=(5., 3.1), layout="constrained"); x.axvline(1/(k.Gamma*a**4), color=GREY, lw=.8)
    x.plot(T, k.a_rg(a, T), color=BLUE, lw=1.7, label="flow equation"); x.plot(T, a*(1 - X/4), color=RUST, lw=1.4, ls="--", label="series, order 1")
    x.plot(T, a*(1 - X/4 + 5*X*X/32), color=DARK, lw=1.4, ls=":", label="series, order 2")
    x.plot(P, amplitude(t, u, k, P), "o", ms=4, mfc="white", mec="k", mew=.9, zorder=4, label="exact solution")
    x.set_xlim(-40, 3040); x.set_ylim(-.12, .62); x.set_xlabel(r"time $t$"); x.set_ylabel("amplitude"); x.legend(loc="upper right"); save(fig, "figure_gain.png")


def figure_limit():
    """Figure 2: amplitude multiplied by (Gamma t)^(1/4) for three initial amplitudes."""
    k = Kernel("negative", 1.4, .5); fig, x = plt.subplots(figsize=(4.6, 3.), layout="constrained"); P = np.geomspace(80, 6000, 14); T = np.geomspace(80, 6000, 200)
    for a, c, m in ((.6, BLUE, "o"), (.4, RUST, "s"), (.25, DARK, "^")):
        t, u = exact(k, a, 6100); x.plot(P, np.array(amplitude(t, u, k, P))*(k.Gamma*P)**.25, m, ms=4, mfc="white", mec=c, mew=1, label=r"$a_0=%g$" % a)
        x.plot(T, k.a_rg(a, T)*(k.Gamma*T)**.25, color=c, lw=1.1, ls="--")
    x.axhline(1, color=GREY, lw=.8); x.set_xscale("log"); x.set_xticks([100, 200, 500, 1000, 2000, 5000]); x.minorticks_off(); x.set_xticklabels(["100", "200", "500", "1000", "2000", "5000"])
    x.set_ylim(.35, 1.3); x.set_xlim(70, 7000); x.set_xlabel(r"time $t$"); x.set_ylabel(r"amplitude $\times\,(\Gamma t)^{1/4}$"); x.legend(loc="lower right"); save(fig, "figure_limit.png")


def figure_local():
    """Figure 3: exact solution and local equation (7.1), with and without friction, for three kernels."""
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7), sharey=True, layout="constrained"); a, T = .4, 3000; P = np.linspace(90, T, 13); Q = np.linspace(90, T, 40)
    for x, (name, m2, title) in zip(ax, (("negative", 1.4, "negative power"), ("positive", .384, "positive power"), ("loop", .3, "loop of two particles"))):
        k = Kernel(name, m2)
        x.plot(Q, amplitude(*local(k, a, T + 100, False), k, Q), color=RUST, lw=1.5, ls="--", label="local equation without friction")
        x.plot(Q, amplitude(*local(k, a, T + 100), k, Q), color=BLUE, lw=1.7, label="local equation with friction")
        x.plot(P, amplitude(*exact(k, a, T + 100), k, P), "o", ms=4, mfc="white", mec="k", mew=.9, zorder=4, label="exact solution")
        x.set_title(title); x.set_xlabel(r"time $t$"); x.set_ylim(.15, .43); x.set_xlim(-60, T + 90)
    ax[0].set_ylabel("amplitude"); fig.legend(*ax[0].get_legend_handles_labels(), loc="outside lower center", ncols=3); save(fig, "figure_local.png")


if __name__ == "__main__":
    os.makedirs(os.path.join(HERE, "figures"), exist_ok=True); figure_gain(); figure_limit(); figure_local()
