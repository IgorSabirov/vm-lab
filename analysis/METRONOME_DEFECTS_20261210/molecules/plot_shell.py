"""Orthogonal projection along the axis of the removed CO2; positions are ideal lattice sites."""
from math import sqrt
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

from analyze import axis_angle, read_csv

ROOT = Path(__file__).resolve().parent
rows = read_csv("co2_2017_shell.csv")
fig, axes = plt.subplots(1, 2, figsize=(8.2, 4.4), layout="constrained")
scale = Normalize(0, 4)
for ax, state, title in zip(axes, ("clean", "vac"), ("Целый кристалл", "Одна вакансия")):
    for row in rows:
        x, y, z = (int(row[i]) for i in ("rx", "ry", "rz"))
        hx, hy = (x - y)/sqrt(2), (x + y - 2*z)/sqrt(6)
        angle = axis_angle(float(row[state+"_dtheta"]), float(row[state+"_dphi"]))
        marker = ax.scatter(hx, hy, c=[angle], norm=scale, cmap="cividis", s=230,
                            edgecolors="#333333", linewidths=.65)
    ax.plot(0, 0, marker="x" if state == "vac" else "o", color="#777777",
            markersize=8 if state == "vac" else 6, markerfacecolor="none")
    ax.set(xlim=(-1.65,1.65), ylim=(-1.55,1.55), aspect="equal")
    ax.set_title(title, fontsize=13)
    ax.axis("off")
fig.suptitle("Поворот 12 соседей центральной молекулы CO₂", fontsize=16, weight="bold")
bar = fig.colorbar(marker, ax=axes, shrink=.68, ticks=[0,1,2,3,4], location="bottom",
                   aspect=32, pad=.08)
bar.set_label("Угол к исходной ориентации, градусы")
fig.savefig(ROOT/"co2_vacancy_shell.png", dpi=180, bbox_inches="tight")
