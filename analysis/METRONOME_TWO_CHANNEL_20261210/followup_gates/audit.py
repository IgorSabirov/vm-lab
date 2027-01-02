"""Verify the saved outputs, stratify by geometry, and produce the report figure."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
out = root / "results"
read = lambda filename: pd.read_csv(out / filename)
risk = read("hazard_geometry.csv")
risk["dead"] = risk.words.where(risk.obstruction_mask > 0, 0)
ticks = risk.groupby(["t", "P"])[["words", "dead"]].sum()
old = pd.read_csv(root / "src/hazard_counts.csv").groupby(["t", "P"])[["at_risk", "fail_next"]].sum()
assert ticks.equals(old.rename(columns={"at_risk": "words", "fail_next": "dead"}).reindex(ticks.index))
assert ticks["words"].sum() == old.at_risk.sum() == 3219418
assert ticks.dead.sum() == old.fail_next.sum() == 2265
eligible = risk[risk.P > 0].copy()
eligible["many"] = eligible.P > 1
effects = []
for start, stop in ((0, 50), (0, 5), (5, 50)):
    rows = eligible[(eligible.t >= start) & (eligible.t < stop)]
    for strata in (["t"], ["t", "length"]):
        cells = rows.groupby(strata + ["many"])[["words", "dead"]].sum().unstack(fill_value=0)
        n0, n1 = cells["words"][False], cells["words"][True]
        d0, d1 = cells["dead"][False], cells["dead"][True]
        both = (n0 > 0) & (n1 > 0)
        total = n0 + n1
        ratio = (d1*n0/total).sum() / (d0*n1/total).sum()
        effects.append(dict(first=start, stop_exclusive=stop, strata="+".join(strata),
                            MH_RR=ratio, overlapping_strata=both.sum(),
                            deaths_in_overlapping_strata=(d0+d1)[both].sum()))
pd.DataFrame(effects).to_csv(out / "adjusted_hazard.csv", index=False)

nodes = read("preimage_nodes.csv").set_index("id")
edges = read("preimage_edges.csv").set_index("parent")
assert len(nodes) == len(edges) == 33440 and edges.index.is_unique
assert nodes.groupby("depth").size().to_dict() == {0:33088, 1:160, 2:160, 3:32}
assert nodes.loc[nodes.depth > 0, "length"].eq(5).all()
core = set(nodes.index[nodes.depth == 0])
entry = set(edges.loc[(edges.parent_depth == 1), "target"])
owners = {}
for i in core:
    if i in owners:
        continue
    orbit = [i]
    j = edges.at[i, "target"]
    while j != i:
        assert j not in orbit and j in core
        orbit.append(j)
        j = edges.at[j, "target"]
    assert len(orbit) == 8
    owners.update(dict.fromkeys(orbit, min(orbit)))
assert len(set(owners.values())) == 4136 and len({owners[i] for i in entry}) == 80

keys = set(nodes.key)
tetra = [(0,0,0),(1,1,0),(1,0,1),(0,1,1)]
def seed_key(word):
    values = [(word >> (4*k)) & 15 for k in (3,2,1,0)]
    return "0;" + ";".join(f"{x},{y},{z},{v}" for (x,y,z),v in zip(tetra,values))
seeds = [i for i in range(65536) if seed_key(i) in keys]
cert = pd.read_csv(root/"src/free_certificates.csv")
assert set(seeds) == set(cert.loc[cert['period'] == 8, 'word']) and len(seeds)==16384
parents = read("3333.csv").query("convention == 2")
assert len(set(parents.positions_and_symbols)) == 16 and set(parents.word.astype(str)) == {"12121212"}

s = read("port_mixes.csv")
s = s[s.grid == s.grid.max()].set_index("detector")
assert s.at["best_both","sigma_min"] > .31 and s.at["null_driven","driven"] < 1e-8
w = read("w2.csv")
free = w[w.released == 1]
assert len(w) == 42 and abs(free.c_true - free.c_recovered).max() < 1e-12
assert abs(free.b_true - free.b_recovered).max() < 1e-12

plt.rcParams.update({"font.size": 10, "axes.spines.right":False, "axes.spines.top":False})
fig, axes = plt.subplots(2, 2, figsize=(10.8,7.5), layout="constrained")
ax = axes[0,0]
h = read("hazard_by_tick.csv").iloc[:6]
ax.bar(h.t-.19, h.d_many, .38, label="Перебор", color="#126b72")
ax.bar(h.t+.19,h.expected_many_at_RR5,.38,label="Модель RR = 5",color="#c87839")
ax.set(xlabel="Такт перед переходом",ylabel="Отказы в группе P > 1",title="T9 · Проверка постоянного риска")
ax.legend(frameon=False)
ax = axes[0,1]
bars=ax.bar([1,2,3,4],[160,160,32,0],color="#126b72")
ax.bar_label(bars, padding=3);ax.set(xticks=[1,2,3,4],ylim=(0,190),xlabel="Расстояние до цикла, шагов",ylabel="Число внешних состояний",title="T8 · Полное дерево предобразов")
ax = axes[1,0]
mix = read("port_scan.csv").groupby("angle_deg").both_norm.min()
ax.plot(mix.index,mix.values,color="#126b72",label="Минимум по фазе")
ax.axhline(s.at["best_both","sigma_min"],ls="--",color="#c87839",label="Точный минимум")
ax.set(xlim=(0,90),ylim=(0,.56),xlabel="Угол смешивания B и C, градусы",ylabel="Норма пары вычетов, нрад·Гц/(мкН·м)",title="S4 · Две моды в одном пробнике")
ax.legend(frameon=False)
ax = axes[1,1]
t=np.linspace(0,1,201)
for chirp,color in ((0,"#126b72"),(-1,"#c87839"),(-2,"#705c9b")):
    ax.plot(t,1+2*chirp*t+(1+chirp**2)*t**2,color=color,label=f"c = {chirp}")
    row = free[(free.k==0)&(free.c_true==chirp)].iloc[0]
    ax.scatter([.5,1],[row.Vhalf_V0,row.Vend_V0],color=color,s=22)
ax.set(xlabel="Время / τ",ylabel="Дисперсия / начальная дисперсия",title="W2 · Одна подготовка, два времени")
ax.legend(frameon=False)
fig.savefig(root/"four_gates.png",dpi=155,bbox_inches="tight")
print(pd.DataFrame(effects).to_string(index=False))
print("Verified 65,536 initial words, 33,440 graph edges and 42 COM series.")
