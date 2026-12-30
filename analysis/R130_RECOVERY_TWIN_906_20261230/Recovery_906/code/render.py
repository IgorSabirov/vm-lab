from pathlib import Path
import csv,json,subprocess,re
def html(src):
 t=subprocess.check_output(['pandoc','--from=gfm','--to=html5','--wrap=none',src],text=True)
 return t.replace('<table>','<div class="tablewrap"><table>').replace('</table>','</table></div>')
report=html('REPORT.md')
report=report[report.find('</h1>')+5:]
monitor={}
for r in csv.DictReader(open('results/trajectories.csv')):
 key=r['law']+r['sign']
 monitor.setdefault(key,[]).append([int(r[c])for c in ('A','Ax','B','Bx','geomA','geomB','clocksA','clocksB')])
part={}
for r in csv.DictReader(open('results/prefix.csv')):
 part.setdefault(r['law']+r['sign']+'_'+r['t'],[]).append([r['ports'],r['word']])
x=Path('code/layout.html').read_text().replace('<!--BODY-->',report).replace('/*DATA*/',json.dumps(monitor,separators=(',',':'))).replace('/*MASKS*/',json.dumps(part,separators=(',',':')))
for k,p in [('E','invariants'),('G','geometry'),('Q','energy')]:
 x=x.replace('<!--'+k+'-->',html(p+'/README.md'))
Path('Recovery_906.html').write_text(x)
# Readable first view even when scripts are disabled by the viewer.
static=['<g font-size="13" fill="#14253d">']
Y=lambda j: 18+(24-j)*150/10
for j in [15,18,21,24]:
 static.append(f'<path d="M40 {Y(j)}H554" stroke="#d4dae3"/><text x="8" y="{Y(j)+4}">{j}</text>')
for i in range(0,13,3):
 static.append(f'<text text-anchor="middle" x="{40+i*42}" y="196">{i}</text>')
for i,col,dash in [(2,'#174eba','none'),(3,'#a44606','6 4')]:
 pts=' '.join(str(40+j*42)+','+str(Y(r[i])) for j,r in enumerate(monitor['G1'][:13]))
 static.append(f'<polyline fill="none" stroke="{col}" stroke-width="3" stroke-dasharray="{dash}" points="{pts}"/>')
static.append('</g>')
x=x.replace('по тактам у двух копий"></svg>', 'по тактам у двух копий" viewBox="0 0 580 206">'+''.join(static)+'</svg>')
x=x.replace('<div id="read" aria-live="polite"></div>','<div id="read" aria-live="polite">На такте +1 у B длины 23 и 22. Геометрия различна.</div>')
x=x.replace('<div id="early">','<div id="early" hidden>')
x=x.replace('<div class="controls">','<noscript>На графике показано кольцо B при прямом ходе G. Для переключения режимов откройте файл в браузере с JavaScript.</noscript><div class="controls">')
Path('Recovery_906.html').write_text(x)
