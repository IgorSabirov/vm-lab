"""Maps in a common scale. One pixel is one cell, contours and phases are not postulated."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator
import numpy as np

ROOT = Path(__file__).resolve().parent


def draw():
    fig, axes = plt.subplots(1, 2, figsize=(8.5, 4.25), layout="constrained")
    fig.suptitle("Один цилиндр меняет распределение света", weight="bold", fontsize=15)
    scale = PowerNorm(gamma=0.5, vmin=0.0, vmax=35.0)
    for ax, state, title in zip(axes, ("clean", "defect"), ("Целая решётка", "Уменьшен центр")):
        with np.load(ROOT / f"data/full_{state}.npz") as array:
            fraction = 100 * array["fraction"]
            ax.set_title(f"{title}\nРадиус {array['radius']:.3f}a  ·  в центре {100 * array['central']:.1f}%".replace(".", ","), fontsize=11)
        image = ax.imshow(fraction, origin="lower", extent=[-4.5,4.5,-4.5,4.5],
                          cmap="cividis", norm=scale, interpolation="nearest")
        ax.add_patch(Rectangle((-.5,-.5), 1, 1, fill=False, edgecolor="white", lw=1.1))
        ax.set_xticks([-4, -2, 0, 2, 4])
        ax.set_yticks([-4, -2, 0, 2, 4])
        ax.set_xlabel("x / a")
    axes[0].set_ylabel("y / a")
    cbar = fig.colorbar(image, ax=axes, shrink=.82, ticks=FixedLocator([0,2,5,10,20,35]))
    cbar.set_label("Доля электрической энергии в ячейке, %")
    fig.savefig(ROOT / "data/photonic_defect.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    draw()
