"""Draw the illustrative payoff lines and the exact reference clock."""

from fractions import Fraction
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def reference_path():
    point = [Fraction(61), Fraction(132), Fraction(122)]
    deficit = Fraction(3)
    path = [point.copy()]
    for phase in range(6):
        first, second = (
            (Fraction(421, 36), Fraction(-34, 3))
            if phase % 2 == 0
            else (Fraction(1, 2), Fraction(7, 24))
        )
        row = phase % 3
        time_to_gate = (
            first * point[(row + 1) % 3]
            + second * point[(row + 2) % 3]
            - point[row]
        )
        point[row] += deficit + 2 * time_to_gate
        path.append(point.copy())
        deficit = time_to_gate
    assert path[-1] == [8 * coordinate for coordinate in path[0]]
    return np.array([[float(value / sum(point)) for value in point] for point in path])


plt.rcParams.update(
    {"font.size": 10, "mathtext.fontset": "stix", "font.family": "DejaVu Sans"}
)
fig, (payoffs, clock) = plt.subplots(
    1, 2, figsize=(6.35, 2.62), gridspec_kw={"width_ratios": [1, 1.15]}
)

# This panel illustrates an upper envelope; it does not depict the clock table.
u = np.linspace(0, 1, 401)
lines = (1.05 - 0.8 * u, np.full_like(u, 0.75), 0.25 + 0.9 * u)
for number, (line, style) in enumerate(zip(lines, ("--", "-.", ":"))):
    payoffs.plot(u, line, style, color="#6b7785", linewidth=1.2)
    x = (0.78, 0.96, 0.17)[number]
    y = (1.05 - 0.8 * x, 0.75, 0.25 + 0.9 * x)[number]
    payoffs.annotate(rf"$\ell_{number}(u)$", (x, y), xytext=(0, 6),
                    textcoords="offset points", ha="center", fontsize=9)
payoffs.plot(u, np.maximum.reduce(lines), color="#245b88", linewidth=2)
for corner in (3 / 8, 5 / 9):
    payoffs.plot(corner, 0.75, "o", color="#245b88", markersize=3.8)
payoffs.set(xlim=(0, 1), ylim=(0.18, 1.24), xlabel=r"$u$", xticks=(0, .5, 1))
payoffs.set_yticks([])
payoffs.set_title("(a)", loc="left")

path = reference_path()
styles = (("#245b88", "-"), ("#a14822", "--"), ("#397452", ":"))
for phase, ((start_x, start_y, _), (end_x, end_y, _)) in enumerate(
    zip(path[:-1], path[1:])
):
    color, style = styles[phase % 3]
    clock.plot((start_x, end_x), (start_y, end_y), style, color=color, linewidth=1.6)
    x, y = np.array((start_x, start_y)) * 0.46 + np.array((end_x, end_y)) * 0.54
    dx, dy = (end_x - start_x) * 0.055, (end_y - start_y) * 0.055
    clock.annotate("", xy=(x + dx, y + dy), xytext=(x - dx, y - dy),
                   arrowprops={"arrowstyle": "-|>", "color": color, "lw": 1})

offsets = ((-12, -1), (5, -5), (6, 3), (-13, -4), (0, -12), (-4, 6))
for phase, ((x, y, _), (dx, dy)) in enumerate(zip(path[:-1], offsets)):
    clock.plot(x, y, "o", color="#32353c", markersize=3)
    clock.annotate(str(phase + 1), (x, y), xytext=(dx, dy),
                   textcoords="offset points", fontsize=9)
clock.set(xlim=(0.14, 0.55), ylim=(0.15, 0.55),
          xlabel=r"$Z_0/\sum_i Z_i$", ylabel=r"$Z_1/\sum_i Z_i$")
clock.set_aspect("equal", adjustable="box")
clock.set_xticks((0.2, 0.3, 0.4, 0.5))
clock.set_yticks((0.2, 0.3, 0.4, 0.5))
clock.set_title("(b)", loc="left")

for axes in (payoffs, clock):
    axes.spines[["top", "right"]].set_visible(False)

fig.tight_layout(pad=0.7)
fig.savefig(Path(__file__).with_name("proof-figure.pdf"),
            metadata={"CreationDate": None, "ModDate": None})
