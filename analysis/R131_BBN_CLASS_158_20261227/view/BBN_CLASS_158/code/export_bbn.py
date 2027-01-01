"""Create the exact three-row input to spectra.py from newly integrated histories."""
from pathlib import Path
import json,csv,sys,hashlib
folder=Path(sys.argv[1])
with open(sys.argv[2],'w') as h:
    writer=csv.writer(h)
    writer.writerow(('case','N_eff','LINX_Yp'))
    for k in ('control_control','pulse_A','pulse_B'):
        j=json.loads((folder/(k+'.json')).read_text())
        assert j['case']==k
        writer.writerow([k,j['N_eff_rad'],j['LINX']['Yp']])
