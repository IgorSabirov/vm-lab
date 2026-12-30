"""Build an offline audit page from the stored reports and trial logs."""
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
def mark(t):
    if not t['first_word']:return '—'
    return t['first_word']+' → '+(t['first_length']or '—')
table='<div class="tablewrap"><table><thead><tr><th>seed</th><th>Вперёд</th><th>Назад</th></tr></thead><tbody>'
for se in range(90731,90747):
    pos,neg=list(csv.DictReader(open(f'trials/2048/{se}.csv')))
    table+=f'<tr><td>{se}</td><td>{mark(pos)}</td><td>{mark(neg)}</td></tr>'
table+='</tbody></table></div>'
txt='<details><summary>Все новые прогоны по скоростям</summary><p>Первый такт различия слов → первый такт различия длин. Тире означает, что до такта 16 различия нет. Для обеих ориентаций указано число шагов от начала.</p>'+table+'</details>'
main=html('REPORT.md');assert '<p>Такты по каждой новой подготовке доступны в Trace_906.html.</p>'in main
page=Path('head.html').read_text()+main.replace('<p>Такты по каждой новой подготовке доступны в Trace_906.html.</p>',txt)
for f,k,label in [('DESIGN.md','pr','План до запуска'),('README.md','readme','Код и повтор')]:
    page+='<details><summary>'+label+'</summary>'+html(f,k)+'</details>'
Path('Trace_906.html').write_text(page+'</main></body></html>')
