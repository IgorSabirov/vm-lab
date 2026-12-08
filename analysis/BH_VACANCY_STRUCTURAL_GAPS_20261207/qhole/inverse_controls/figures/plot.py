"""Plot measurements from dynamics.json; pass input JSON and output SVG paths."""
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

runs = json.loads(Path(sys.argv[1]).read_text())["runs"]
plt.rcParams.update({"svg.fonttype": "none", "font.size": 10, "font.family": "DejaVu Sans"})
fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
colors = {64:"#bbbbbb",128:"#bb711f",256:"#5585a5",512:"#288d79",1024:"#263e68"}

for n, color in colors.items():
    def history(scale):
        return next(r["history"] for r in runs if r["n"]==n and r["scale"]==scale and
                    r["compensated"] and r["width"]==0 and r["box"]<110 and r["cfl"]==.42)
    left, right = history(.97), history(1.03)
    axes[0].plot([p["t"] for p in left], [p["core"] for p in left], color=color, linewidth=1.7)
    axes[1].plot([p["t"] for p in right],
                 [p["crossings"][0] if p["core"]<1 and p["crossings"] else np.nan for p in right],
                 color=color, label=str(n), linewidth=1.7)
axes[0].axhline(1,color="#746f69",ls=":",lw=1)
axes[0].set(title="Сжатие на 3%",ylabel="Модуль поля в центре")
axes[1].set(title="Расширение на 3%",ylabel="Радиус центральной полости, MR")
axes[1].legend(title="n",frameon=False,loc="upper left", ncols=2)
for ax in axes:
    ax.set(xlim=(0,24),xlabel="Время, Mt")
    ax.grid(axis="y",alpha=.2)
    ax.spines[["right","top"]].set_visible(False)
fig.savefig(sys.argv[2],metadata={"Date":None})
