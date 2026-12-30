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
D=read('q7/runs/two_time.csv')
Q={tag:[float(next(r['n']for r in D if int(r['R'])==10 and r['label']==tag and float(r['t'])==t))for t in [-.5,.5]] for tag in ['mixed','min','min*','max','triangle_1_-1']}
C={r['label']:[float(r['c4']),float(r['c7'])] for r in read('q7/runs/powers.csv') if r['label']in Q}
R=read('ring/results/all.csv')
A={}
for key in ['906','7BC','46980']:
    g=[r for r in R if r['support']==key and r['sign']=='1']
    m=len(g[0]['colors'])
    a=[0]*(m+1)
    for r in g:
        if r['class'].endswith('A'):
            for c in '123':
                n=r['colors'].count(c)
                for j in range(n+1): a[m-n+j]+=math.comb(n,j)*3**(n-j)*(-2)**j
    A[key]=[i/3**(m+1)for i in a]
shell=Path('template.html').read_text()
for i,key in enumerate(['что-определяет-интенсивность-и-направление','кольцо-906']):
    section=3 if i==0 else 5
    pos=txt.index('</h2>',txt.index(f'id="h{section}"'))+5
    mark='Q'if i==0 else 'R'
    tag=shell.split('<!--'+mark+'-->')[1]
    txt=txt[:pos]+tag+txt[pos:]
    shell=re.sub('<!--'+mark+'-->.*?<!--'+mark+'-->','',shell,flags=re.S)
Path('Gen_906.html').write_text(shell.replace('INSERT_REPORT',txt).replace('QDATA',json.dumps(Q)).replace('CDATASET',json.dumps(C)).replace('RDATA',json.dumps(A)))
