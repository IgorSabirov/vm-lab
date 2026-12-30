from pathlib import Path
import re,html,json,csv
root=Path(__file__).resolve().parent
def esc(t):return re.sub(r'\*\*(.+?)\*\*',r'<strong>\1</strong>',html.escape(t))
def read(name):
    with open(root/'runs/data'/name)as f:return list(csv.DictReader(f))
cases={}
for r in read('controls.csv'):
    u,c,v=r['XOR_LCR']
    if c!='1':continue
    w=r['out']
    cases[u+v]={'P':r['P'],'before':r['natural_input'],'Q':r['natural_preL'],'w':w,
    'branch':{'11':'Возврат всего кольца','10':'Рост без возврата R','01':'Рост без возврата R','00':'Возврат R на новом масштабе'}[u+v],
    'seq':{str(int(a['t'])):a['state']for a in read('walk.csv')if a['word']==w and abs(int(a['t']))<=6}}
switch="""<section class="widget" id="switch"><div class="cap">Опыт 1 &nbsp;·&nbsp; биты памяти до L</div>
<div class="config"><button class="bit" id="u" aria-pressed="true">Левый u = 1</button><button class="bit" id="v" aria-pressed="true">Правый v = 1</button></div>
<div class="micro">Измените любой бит. Слой X = 0132 остаётся общим.</div>
<div class="cells" id="stages"></div>
<div id="branch" role="status"></div>
<div class="divider"></div>
<div class="config trip"><button id="minus" aria-label="Предыдущий такт">−</button><label for="tm" id="time">t = 0</label><button id="plus" aria-label="Следующий такт">+</button><button id="zero">К контакту</button></div>
<input id="tm" type="range" min="-6" max="6" value="0" aria-label="Номер такта">
<div id="word" class="tiles"></div><div class="micro" id="seam"></div>
<noscript>При выключенных сценариях используйте таблицу над панелью.</noscript>
</section>"""
returns="""<section class="widget" id="returns"><div class="cap">Опыт 2 &nbsp;·&nbsp; возвращение DFE</div>
<div class="config"><button id="back" aria-pressed="false">−t &nbsp; Назад</button><button id="forward" aria-pressed="true">+t &nbsp; Вперёд</button></div>
<div class="config"><label id="step" for="index">Возврат 1</label><input id="index" type="range" value="1" min="1" max="30" aria-label="Номер возврата"></div>
<div class="numbers"><div><small>Такт</small><b id="tval"></b></div><div><small>Длина</small><b id="length"></b></div><div><small>До следующего</small><b id="delay"></b></div></div>
<div id="rword"></div><div class="micro" id="exp"></div></section>"""
lines=(root/'REPORT.md').read_text().splitlines()
out=[];i=0
while i<len(lines):
    t=lines[i].strip();i+=1
    if not t:continue
    if t.startswith('# '):
        out.append('<h1>'+esc(t[2:])+'</h1>');continue
    if t.startswith('## '):
        n,head=t[3:].split(' ',1)
        out.append('<h2 id="s'+n+'"><span>'+n+'</span>'+esc(head.strip())+'</h2>');continue
    if t.startswith('|'):
        rows=[t]
        while i<len(lines)and lines[i].startswith('|'):rows.append(lines[i]);i+=1
        out.append('<div class="table"><table>')
        for j,r in enumerate(rows):
            if r.startswith('| ---'):continue
            cell='th' if not j else 'td'
            out.append('<tr>'+''.join('<'+cell+'>'+esc(s.strip())+'</'+cell+'>'for s in r.strip('|').split('|'))+'</tr>')
        out.append('</table></div>');continue
    if t.startswith('`'):out.append('<div class="eq">'+esc(t[1:-1])+'</div>');continue
    if t.startswith('<!-- @'):
        t=t[5:-4]
        out.append({'@switch':switch,'@returns':returns}[t]);continue
    out.append('<p'+(' class="lead"' if len(out)==1 else '')+'>'+esc(t)+'</p>')
    if t.startswith('В архиве находятся'):pass
template=(root/'base.html').read_text()
(root/'REPORT.html').write_text(template.replace('@@BODY@@','\n'.join(out)).replace('@@DATA@@',json.dumps(cases,ensure_ascii=False)))
