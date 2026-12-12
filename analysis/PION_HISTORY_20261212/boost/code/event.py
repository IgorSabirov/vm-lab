from pathlib import Path
import sys,csv,json
D=Path(sys.argv[1])
examples=[]
for name in ['flat','P2']:
    tab=list(csv.DictReader((D/(name+'_example.csv')).open()))
    vectors=[[float(r[q]) for q in ('E','px','py','pz')] for r in tab if r['sign']=='1' and r['frame']=='CM']
    examples.append(dict(id=int(tab[0]['pair_index']),k=vectors))
beta=json.loads((D/'input.json').read_text())['1']['beta']
template=Path(__file__).with_name('example.html').read_text()
(D/'PION4G.html').write_text(template.replace('EVENTS_JSON',json.dumps(examples)).replace('BETA_LITERAL',str(beta)))

