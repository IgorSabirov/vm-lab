"""Analyze the tabulated CO2 configurations without simulating their dynamics.

python analyze.py
python analyze.py --pdf path/to/arXiv_1809.04291.pdf  # re-extract 2018 data with pdftotext
"""
import argparse
import csv
import hashlib
import math
import re
import subprocess
from collections import defaultdict
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent
PDF_SHA = "cb65b118a75cbc88343740d70ae5f66c6416e449d9411f2d2ac418e1e65a1208"


def read_csv(name):
    with (ROOT / name).open() as file:
        return list(csv.DictReader(file))


def write_csv(name, cols, rows):
    with (ROOT / name).open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(cols)
        writer.writerows(rows)


def extract_table(pdf):
    """Read Table 2, page 7, doing separate completeness checks on both halves."""
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA:
        raise ValueError("PDF hash differs from the version used for this comparison.")
    table = subprocess.check_output(["pdftotext", "-f", "7", "-l", "7", "-layout", str(pdf), "-"],
                                    text=True)
    block = None
    rows = []
    for line in table.replace("\x01", "").splitlines():
        if "No vacancy" in line:
            block = "clean"
        elif "Single vacancy" in line:
            block = "vac"
        else:
            match = re.match(r"^\s*(\d+)\s+<[^>]+>\s+(.+)$", line)
            if match and block:
                values = match[2].split()
                if len(values) != 6:
                    raise ValueError(line)
                for col, temp in enumerate((0, 100, 200)):
                    rows.append((block, int(match[1]), temp, *values[2*col:2*col+2]))
    ids = {int(row["id"]) for row in read_csv("co2_2017_shell.csv")}
    keys = {(s, i, t) for s, i, t, _, _ in rows}
    assert len(rows) == 72 and keys == {(s,i,t) for s in ("clean","vac") for i in ids for t in (0,100,200)}
    write_csv("co2_2018_table2.csv", ["state","id","T_K","dr_A","angle_deg"], rows)


def axis_angle(dtheta, dphi):
    """Angle between the ideal director and the relaxed director; phi(ideal) cancels."""
    theta = math.radians(54.7)  # ideal value to the precision of Table 3
    theta2 = theta + math.radians(dtheta)
    dot = math.cos(theta)*math.cos(theta2) + math.sin(theta)*math.sin(theta2)*math.cos(math.radians(dphi))
    return math.degrees(math.acos(min(1, abs(dot))))


def analyze():
    group = {}
    shell = defaultdict(list)
    for row in read_csv("co2_2017_shell.csv"):
        # rx, ry, rz are ideal cell coordinates in units a/2. The removed axis is [111].
        r = [int(row[k]) for k in ("rx", "ry", "rz")]
        assert sum(x*x for x in r) == 2
        name = "near_oxygen_ends" if sum(r) else "equatorial"
        group[int(row["id"])] = name
        for state in ("clean", "vac"):
            disp = [float(row[f"{state}_d{k}"]) for k in "xyz"]
            inward = -sum(x*y for x,y in zip(r,disp)) / math.sqrt(2)
            angle = axis_angle(float(row[state+"_dtheta"]), float(row[state+"_dphi"]))
            shell[(state, name)].append((inward,angle))
    assert len(group) == 12 and list(group.values()).count("equatorial") == 6
    summary = [(state, name, mean(x[0] for x in values), mean(x[1] for x in values))
               for (state, name), values in sorted(shell.items())]
    write_csv("summary_2017.csv", ["state","group","mean_inward_A","mean_angle_deg"], summary)
    rows = read_csv("co2_2018_table2.csv")
    values = {(row["state"], int(row["T_K"]), int(row["id"])):(row["dr_A"], row["angle_deg"])
              for row in rows}
    assert len(rows) == len(values) == 72
    by_group = defaultdict(list)
    for (state,temp,i),(dr,angle) in values.items():
        by_group[(state,temp,group[i])].append((float(dr),float(angle)))
    summary = []
    for (state,temp,name),sub in sorted(by_group.items()):
        assert len(sub) == 6
        summary.append((state,temp,name,mean(x[0] for x in sub),mean(x[1] for x in sub)))
    write_csv("summary_2018.csv",["state","T_K","group","mean_dr_A","mean_angle_deg"],summary)
    for col, key in enumerate(("dr_A", "angle_deg")):
        same = sum(values["vac",200,i][col] == values["clean",0,i][col] for i in group)
        print(f"vac 200 K vs clean 0 K, {key}: {same}/12 identical at printed precision")
    print("Means written to summary_2017.csv and summary_2018.csv.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--pdf", type=Path)
    args = cli.parse_args()
    if args.pdf:
        extract_table(args.pdf)
    analyze()
