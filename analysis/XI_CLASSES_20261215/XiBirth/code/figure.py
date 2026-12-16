"""Build the self-contained Russian companion to the exact n=12 table."""
import csv,json
from pathlib import Path
root=Path(__file__).resolve().parents[1]
series={}
for row in csv.DictReader((root/'runs/exact/trace12.csv').open()):
    series.setdefault(row['control'],[]).append([row[k] for k in ['field_by_node_GpGmEpEm','B_before','new_B','mG','mE','distance','visible_sites']])
assert list(map(len,series.values()))==[49]*6
(root/'XiBirth.html').write_text((root/'code/template.html').read_text().replace('@@DATA@@',json.dumps(series,separators=(',',':'))))
