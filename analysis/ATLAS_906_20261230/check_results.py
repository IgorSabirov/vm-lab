"""Read the reference tables, independently of the model implementations."""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDIES = json.loads((HERE / "inventory.json").read_text())["objects"]


def rows(k, rel, **where):
    with (HERE.parents[1] / STUDIES[k]["root"] / rel).open(newline="") as stream:
        return [row for row in csv.DictReader(stream)
                if all(row[col] == str(val) for col, val in where.items())]


def expect(k, value, expected):
    if value != expected:
        raise ValueError((k, value, expected))
    print(k, value)


def integers(r, *names):
    return tuple(int(r[c]) for c in names)


for rate in (1024, 2048):
    [r] = rows("Lead", f"out/{rate}/coverage.csv", sign=0, subset="all")
    expect(f"Lead {rate}", integers(r, "N", "issued", "abstain", "errors"), (24960, 14891, 10069, 0))
    arms = rows("Trace", "new_summary.csv", rate=rate)
    arms = [r for r in arms if r["sign"] in ("1", "-1")]
    expect(f"Trace {rate}", tuple(sum(int(r[c]) for r in arms)
           for c in ("n", "word_changes", "length_changes", "length_changes_no_R")), (32, 15, 12, 0))
    pairs = rows("Origin", "history/transfer.csv", rate=rate)
    expect(f"Origin {rate}", (len(pairs), sum(int(r["first_length"]) > 0 for r in pairs)), (64, 4))
    sel = rows("Origin", "history/selected.csv", rate=rate, seed=90816,
               w="539A0", u="593A0", sign=-1)
    expect("90816 common frames", [int(r["k"]) for r in sel
           if 3 <= int(r["k"]) <= 12 and r["named_equal"] == "1"], list(range(3, 13)))
    [r] = [r for r in sel if r["k"] == "13"]
    expect("90816 next lengths", integers(r, "L1", "L2"), (10, 9))

cold = rows("Passage", "cold_cases.csv", rate=2048)
expect("Passage cold", (len(cold), sum(int(r["meet"]) > 0 for r in cold),
       sum(int(r["first_length"]) > 0 for r in cold)), (64, 6, 3))
for src, counts in (("G4", (16, 12, 8, 7)), ("cloud", (24, 3, 3, 0))):
    [r] = rows("Load", "tables/groups.csv", source=src, sign="p", level="090")
    expect("Load " + src, integers(r, "total", "intact", "mechanical", "druse_both"), counts)
for space in ("box", "free"):
    series = rows("Stop", "tables/cases.csv", group=space)
    returns = [r["tag"] for r in series if r["D"] == "1" and r["found"] == "1"]
    expect("Stop " + space, (len(series), sum(int(r["D"]) for r in series), returns),
           (32, 4, ["box_3m101_p"] if space == "box" else []))

identities = []
for mode, counts in (("paths", (54, 11)), ("refine", (30, 3)), ("free", (18, 0))):
    atoms = rows("Seam", f"tables/{mode}.csv")
    gained = {r["id0"] for r in atoms if r["global_gain"] == "1"}
    seam = {r["id0"] for r in atoms if r["gain_mixed"] == "1"}
    expect("Seam " + mode, (len(gained), len(seam)), counts)
    identities.append(seam)
expect("Seam common atom IDs", len(identities[0] & identities[1]), 0)
[r] = rows("Reach", "results/prepost.csv", F=1.0, ID="M14")
expect("Reach pre", float(r["Dpre"]) - float(r["D0pre"]), 0.0)
for run in ("fine", "radau"):
    [r] = rows("Reach", "results/convergence.csv", F=1.0, ID="M14", run=run)
    expect("Reach " + run, round((float(r["D"]) / float(r["D0"]) - 1) * 1e6, 5), 4.24936)
