"""Plot the reported transfers, projected survival, and suspended COM impulse."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter
root = Path(__file__).resolve().parent
def table(path):
    return np.genfromtxt(root / path, names=True, delimiter=",")
blue, orange, green = "#186495", "#b44720", "#267257"
fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.6), layout="constrained")
ax = axes[0, 0]
m = table("fw/frequency_phase.csv")
f = np.unique(m["frequency_Hz"])
p = np.unique(m["drive_deg"])
db = 20 * np.log10(np.hypot(m["re"], m["im"]).reshape(len(f), len(p)))
g = ax.pcolormesh(f, p, db.T, cmap="cividis", shading="nearest", rasterized=True)
ax.axvline(8.85550, ls=":", color="white")
ax.set(xlabel="Частота привода, Гц", ylabel="Фаза привода, °", title="A   Порт B при радиусе 70 мм")
fig.colorbar(g, ax=ax, label="дБ от 1 нрад/(мкН·м)")
ax = axes[0, 1]
v = table("fw/geometry.csv")
for positive, style, color, caption in [(True, "o", blue, "выше корня"), (False, "x", orange, "ниже корня")]:
    subset = v[(v["dR_mm"] > 0) == positive]
    ax.loglog(abs(subset["dR_mm"]), subset["B_intensity"], style, color=color, label=caption, ms=7)
radius = np.array([.09, .88])
ax.loglog(radius, .177 * radius**2, "--", color="#454545", label="наклон 2")
ax.set(xlabel="Модуль отстройки радиуса, мм", ylabel="Мощность отклика B, [нрад/(мкН·м)]²", title="Б   Геометрическая настройка нуля")
ax.legend(frameon=False)
ax = axes[1, 0]
free = table("r130/free_0_times.csv")
rand = [table("r130/random_%d_times.csv" % seed)["present"] for seed in [12801,12802,12803]]
ax.fill_between(free["t"], np.min(rand,axis=0), np.max(rand,axis=0), color=green, alpha=.28)
ax.plot(free["t"], np.mean(rand,axis=0), color=green, ls="--", label="случайная развилка · 3 серии")
ax.plot(free["t"], free["present"], color=blue, label="предпочитать верхнее")
ax.set(xlabel="Завершённые такты", ylabel="Число живых стартов", title="В   R130 · все 65 536 стартов")
ax.legend(frameon=False);ax.ticklabel_format(style="plain", axis="y", useOffset=False)
ax = axes[1, 1]
w = table("sw/w2.csv")
for release, chirp, line, mark, col, label in [(1,0,"-","o",blue,"свободный, без корреляции"),(1,1,"--","s",orange,"свободный, с корреляцией")]:
    v=w[(w["release"]==release)&(w["chirp"]==chirp)]
    ax.plot(v["k"],v["ratio"],line,marker=mark,color=col,label=label)
ax.set(xlabel="k в ℏₑфф = ℏ × 10ᵏ",ylabel="2 M ΔX(0) ΔX(τ) / (ℏₑфф τ)",ylim=(.9,1.55),title="Г   Свободный центр масс · 5 мс")
ax.legend(frameon=False,loc="center left")
for a in axes.flat:
    a.title.set_fontweight("bold")
    a.title.set_fontsize(12)
for a in [axes[0,1],axes[1,0],axes[1,1]]: a.grid(alpha=.18)
fig.savefig(root/"three_checks.png",dpi=165)
