"""Render the stand-alone Russian-language report and interactive event panel."""
from pathlib import Path
from collections import defaultdict
import json,csv,subprocess,re,os
os.chdir(Path(__file__).resolve().parent)
def rows(f):return list(csv.DictReader(open('results/'+f+'.csv')))
def html(path,key=''):
    t=Path(path).read_text()
    if key:
        t=re.sub(r'^(#{1,4}) ',r'#\1 ',t,flags=re.M)
        t=re.sub(r'\[([^\]]+)\]\((?!https?:)([^)]+)\)',r'\1',t)
    t=re.sub(r'\\rm (\w+)',r'\\mathrm{\1}',t)
    s=subprocess.check_output(['pandoc','-f','markdown+tex_math_dollars+tex_math_single_backslash','-t','html5','--mathml','--wrap=none','--id-prefix='+key+'-'],input=t,text=True)
    s=re.sub('<colgroup>.*?</colgroup>','',s,flags=re.S)
    s=re.sub('<table[^>]*>','<div class="tablewrap" tabindex="0"><table>',s).replace('</table>','</table></div>')
    s=re.sub(r'(<math [^>]*display="block"[^>]*>.*?</math>)',r'<span class="mathbox" tabindex="0">\1</span>',s,flags=re.S)
    if not key:s=re.sub(r'<h2 id="[^"]*">([1-6])\.',r'<h2 id="s\1">\1.',s)
    return s
groups={}
for f in ['history/direct.csv','history/longest.csv','history/selected.csv']:
    for r in csv.DictReader(open(f)):
        if r['rate']!='2048':continue
        k=tuple(r[t]for t in ('w','u','sign','seed','port'))
        groups.setdefault(k,{})[int(r['k'])]=r
order=['539A0','56E80','5B320','3FE']
data=[list(groups[k].values())for k in sorted(groups,key=lambda a:(0 if a[3]=='90816' else 1 if a[3] in ('90600','90601') else 2,order.index(a[0]) if a[0] in order else 4))]
assert all(len(d)==16 for d in data)
panel=Path('panel.html').read_text().replace('__TABLE__',json.dumps(data,separators=(',',':')))
main=html('REPORT.md')
assert '<h2 id="s4">' in main
main=main.replace('<h2 id="s4">',panel+'<h2 id="s4">')
out=Path('head.html').read_text()+main+'<h2>Проверка и подробности</h2>'
for file,name in [('contact','Силовые контакты и производные'),('persistence','Продление трёх пар и классы историй'),('legacy_control','Контроль возмущениями той же величины'),('history','Отбор совпадений и прямая проверка'),('','Данные и команды')]:
    out+='<details><summary>'+name+'</summary>'+html((file+'/REPORT.md') if file else 'README.md',file or 'replay')+'</details>'
out+='</main></body></html>'
Path('Origin_906.html').write_text(out)
