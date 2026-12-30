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
def table(p):
    with open(p)as f:return list(csv.DictReader(f))
def pack(r):
    d=[int(r['d'+str(n)])for n in range(16)]
    n=int(r.get('observed')or r.get('length'));assert n==sum(d)and n>0
    return dict(d=d,obs=n,med=float(r.get('median_observed')or r.get('median')),cens=int(r['censored']),no=int(r['no_word']))
archive={(r['cohort'],r['pattern'],r['sign']):r for r in table('lag/data/summary.csv')if r['rate']=='2048'}
fresh={(r['sample'],r['pair'],r['sign']):r for r in table('out/2048/distribution.csv')}
data={}
for k,c,p,label in [('old','colors','*','Архив · 7BC и 46980'),('old','colors','7BC','Архив · все раскраски 7BC'),('old','colors','46980','Архив · все раскраски 46980'),('old','long','*','Архив · длинные A и B'),('new','new','all','Новые кольца · четыре пары')]+[('new','new',a,'Новые кольца · '+a)for a in ['168/171','91/102','106/107','0/1']]:
    src=archive if k=='old' else fresh
    data['group'+str(len(data))]=[label,pack(src[c,p,'1']),pack(src[c,p,'-1'])]
panel=Path('panel.html').read_text().replace('__DATA__',json.dumps(data,ensure_ascii=False,separators=(',',':')))
tag='<p>Распределение задержек по каждому целому такту приведено в интерактивном графике.</p>'
main=html('REPORT.md')
assert tag in main
out=Path('head.html').read_text()+main.replace(tag,panel)
out+='<h2 id="ann">Доказательства и воспроизведение</h2>'
for k,f,title in [('design','PROTOCOL.md','План, зафиксированный до запуска'),('local','proof/REPORT.md','Почему первые два такта защищены от будущих обменов'),('prior','lag/REPORT.md','Архивные задержки по каждой паре'),('ind','independent/REPORT.md','Независимый перебор и ограничения выборки'),('files','README.md','Файлы и команды повтора')]:
    out+='<details><summary>'+title+'</summary>'+html(f,k)+'</details>'
out+='</main></body></html>'
Path('Lead_906.html').write_text(out)
