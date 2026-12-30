from pathlib import Path
import json,sys
dst=Path(sys.argv[1])
with (dst/'anchors.txt').open('w') as f:
    for row in json.load((dst/'certificates.json').open()):
        print(*(row[k] for k in ['word','sign','anchor','duration0','duration_slope']),file=f)
