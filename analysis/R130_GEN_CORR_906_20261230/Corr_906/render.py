"""Offline HTML report. Build with Python 3 and Pandoc."""
from pathlib import Path
import re,subprocess,json,csv,os,math
os.chdir(Path(__file__).resolve().parent)
def read(f):return list(csv.DictReader(open(f)))
txt=subprocess.check_output(['pandoc','-f','markdown+tex_math_dollars','-t','html5','--mathml','--wrap=none','REPORT.md'],text=True)
assert '$' not in txt and 'EQUAL_VALUE' not in txt
txt=re.sub(r'<colgroup>.*?</colgroup>','',txt,flags=re.S)
txt=txt.replace('<table>','<div class="tablewrap" tabindex="0"><table>').replace('</table>','</table></div>')
txt=re.sub(r'(<math [^>]*display="block"[^>]*>.*?</math>)',r'<span class="mathbox" tabindex="0">\1</span>',txt,flags=re.S)
for n in range(1,9):
    txt=re.sub('<h2 id="[^"]*">'+str(n)+r'\.',f'<h2 id="h{n}">{n}.',txt)
D=read('local/results/trajectory6.csv')
Z={x:[[[float(r[k]) for k in ['ImC','N','ImC_abs_t7']]for r in D if r['input']==x and sign*float(r['t'])>0]for sign in [-1,1]]for x in ['125','136','246','147','357']}
assert all(len(vals)==12 for row in Z.values()for vals in row)
a,widget,b=Path('template.html').read_text().split('<!--PANEL-->')
body=txt.replace('<!--READOUT-->',widget)
assert body.count('id="panel"')==1 and body.count('<table>')==7
x=(a+b).replace("INSERT_REPORT",body).replace('SERIESDATA',json.dumps(Z))
assert all(x.count(f'id="h{j}"')==1 for j in range(1,9))
Path('Corr_906.html').write_text(x)
