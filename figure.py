"""Unconstrained numerical searches in ordered gap and mass coordinates."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from screens import solve

L = np.log(4)
color = "#00685E"
ink = "#16304A"
fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.4))
for ax, n in zip(axs, [4, 12]):
    t, err, d, p = solve(n, L)
    x = np.r_[0, np.cumsum(d)] / L
    ax.vlines(x, 0, p, color=color, lw=2.6)
    ax.plot(x, p, "o", color=color, ms=6)
    ax.set_xlabel(r"Normalized position $x_i/L$")
    ax.set_ylabel(r"Mean delay fraction $p_i$")
    ax.set_title(f"{n} screens    ·    $C_1$ = {t:.6f}", color=ink, size=12)
    ax.set_ylim(0, 0.335)
    ax.set_xlim(-0.04, 1.04)
    ax.set_axisbelow(True)
    ax.grid(axis="y", alpha=0.2)
fig.tight_layout()
fig.savefig("screens.png", dpi=180)
