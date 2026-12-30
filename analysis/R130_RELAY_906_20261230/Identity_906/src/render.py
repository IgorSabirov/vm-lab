from atlas import *
import subprocess,json,re
from pathlib import Path
def select(id,label,items,start):
 return '<label>'+label+'<select id="'+id+'">'+''.join('<option value="'+k+'"'+(' selected'if k==start else '')+'>'+v+'</option>'for k,v in items)+'</select></label>'
def series(w,s):
 z=dense.parse(w);out=[]
 for j in range(24):
    y,u=dense.step(z,s)
    e=sum(1<<(4*i+b)for i,b,*_ in marks(y,s))
    out.append([len(u)-len(z),int(any(i==2 and m&6==6 for m,i,k in y)),e])
    z=u
 return out
def build():
 A=list(csv.DictReader(open('four/inputs.csv')));d={};checks={}
 for r in A:
    k=r['example'];w,v=r['left'],r['right']
    d[k]=[w,v,r['left_occupancy'],r['right_occupancy']]
    for s in (1,-1):
        p,q=series(w,s),series(v,s)
        assert all(a[:2]==b[:2]for a,b in zip(p,q))
        d[k].append([p,q])
 for r in csv.DictReader(open('four/results.csv')):
    k,s,u=r['example'],int(r['sign']),r['readout']
    if u[0]!='E':continue
    mask=1<<(int(u[1])*4+int(u[2]))
    p,q=d[k][4+(s==-1)]
    j=next((j for j,(a,b)in enumerate(zip(p,q))if (a[2]^b[2])&mask),-1)
    assert j==int(r['first_j']or -1)
    checks[k+str(s)+u[1:]]=j
 return d,checks
d,k=build()
panel='<section><h3>Что прочитает одна выбранная пара</h3><div class="controls">'+select('case','Привязка',[('1','Первое начало'),('2','После перенумерации')],'1')+select('sign','Ход',[('1','Вперёд'),('-1','Назад')],'1')+select('pair','Третий канал',[('off','Отключён')]+[(str(i)+str(j),f'A{i} B{j}')for i,j in product(range(4),repeat=2)],'02')+'</div><div id="answer" aria-live="polite"></div><p class="hint">Таблица показывает десять шагов от одного среза. D здесь дан по направлению расчёта. Полное совпадение на луче проверено по всем блокам. Нумерация шагов начинается с нуля.</p></section>'
script='const examples='+json.dumps(d,separators=(',',':'))+',results='+json.dumps(k,separators=(',',':'))+';\n'+Path('src/ui.js').read_text()
body=subprocess.check_output(['pandoc','-f','gfm+raw_html','-t','html5','--wrap=none','REPORT.md'],text=True)
assert '<!--PANEL-->'in body
body=body.replace('<!--PANEL-->',panel).replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>')
nav=''.join(f'<a href="#{i}">{v}</a>'for i,v in zip(re.findall('<h2 id="(.*?)"',body),['Расстановка','Фаза','Три канала','Декодер','Границы'],strict=True))
html='''<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>906 · Что восстанавливает третий канал</title><style>'''+Path('src/style.css').read_text()+''' .signal{font-variant-numeric:tabular-nums;background:white;font-size:16px}.signal th,.signal td{min-width:34px;text-align:center;padding:7px 8px}.signal td:first-child,.signal th:first-child{text-align:left;white-space:nowrap}.active{background:#ffdd96;font-weight:750;outline:1px solid #8a3d0d;outline-offset:-1px}.outcome{font-size:1.08em;font-weight:700;line-height:1.4} code{font-family:ui-monospace,monospace}</style></head><body id="top"><header>СЕРИЯ 906 &nbsp; / &nbsp; ИМЕННЫЕ МЕТРОНОМЫ</header><nav>'''+nav+'''</nav><main><noscript><style>section{display:none}</style></noscript>'''+body+'''<p><a href="#top">К началу ↑</a></p></main><footer>Серия 906 · Данные и код в Identity_906.zip</footer><script>'''+script+'''</script></body></html>'''
Path('Identity_906.html').write_text(html)
