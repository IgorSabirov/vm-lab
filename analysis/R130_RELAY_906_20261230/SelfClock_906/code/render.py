from pathlib import Path
import csv,json,subprocess,re
def select(id,title,items,base):
    return '<label>'+title+'<select id="'+id+'">'+''.join('<option value="'+str(v)+'"'+(' selected' if str(v)==str(base) else '')+'>'+str(n)+'</option>' for v,n in items)+'</select></label>'
def options(seq):return [(k,k)for k in seq]
def load(n):return list(csv.DictReader(open('results/'+n+'.csv')))
s={};c={}
for r in load('single'):
    s.setdefault(r['letters'],{})[r['sign']]=[int(r['t'+str(k)]) for k in range(10)]
for r in load('pair_channels'):
    c.setdefault(r['word'],{})[r['sign']]=[r[p] for p in ('A0B2','A1B0','A2B1')]
assert len(s)==16 and len(c)==729
def panel(title,controls,shown,foot):
    return '<section><h3>'+title+'</h3><div class="controls">'+controls+'</div><div aria-live="polite" id="'+shown+'"></div><p class="hint">'+foot+'</p></section>'
v=panel('Один метроном A₂B₀',select('word','Старт',options(s),'WUVUU')+select('ray','Луч',[('1','Вперёд'),('-1','Назад')],'1')+select('depth','Отметок',options(range(1,11)),4)+select('metric','Данные',[('0','Сроки'),('1','Промежутки'),('2','Вторые разности')],2),'out','Список содержит все слова, дающие выбранную запись по одной паре. Сроки отсчитываются от одной подготовки. При выборе разностей начальные сроки не передаются.')
u=panel('Достаточно ли одной пары?',select('target','Старт',options(['6BD','E79','79E','BD6','7BC','B7C','6F9']),'6BD')+select('side','Направление',[('b','Оба'),('1','Вперёд'),('-1','Назад')],'b')+select('which','Часы',[('1','A₁B₀'),('0','A₀B₂'),('2','A₂B₁'),('01','A₀B₂ и A₁B₀'),('02','A₀B₂ и A₂B₁'),('12','A₁B₀ и A₂B₁'),('012','Все три выбранные')],'01')+select('window','Тактов на луч',options(range(1,9)),8),'out2','В строках 1 обозначает прохождение, 0 обозначает его отсутствие. Решение ищется среди 729 раскрасок. Внизу показаны общие цвета оставшихся кандидатов. Знак ? означает неоднозначность.')
body=subprocess.check_output(['pandoc','-f','markdown+pipe_tables+tex_math_dollars+raw_html','-t','html5','--mathml','--wrap=none','REPORT.md'],text=True)
for name,x in [('PANEL',v),('MIRROR',u)]:
    assert body.count('<!--'+name+'-->')==1
    body=body.replace('<!--'+name+'-->',x)
body=body.replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>')
ids=re.findall(r'<h2 id="([^"]+)"',body)
nav=''.join(f'<a href="#{i}">{j+1} · {v}</a>'for j,(i,v) in enumerate(zip(ids,['Условия','Прямой ход','Обратный ход','Две пары','Уравнения','Перебор','Границы'],strict=True)))
def dump(v):return json.dumps(v,separators=(',',':'))
js='const s='+dump(s)+',c='+dump(c)+';\n'+Path('code/ui.js').read_text()
html='''<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>906 · Когда третий цвет становится слышен по времени</title><style>'''+Path('code/style.css').read_text()+'''</style></head><body id="top"><header>ДИНАМИЧЕСКИЕ КОЛЬЦА &nbsp; / &nbsp; 906 &nbsp; / &nbsp; ЦВЕТ И ВРЕМЯ</header><nav>'''+nav+'''</nav><main><noscript><style>section{display:none}</style></noscript>'''+body+'''<p><a href="#top">К содержанию ↑</a></p></main><footer>Серия 906 · Код, таблицы и доказательства в SelfClock_906.zip</footer><script>'''+js+'''</script></body></html>'''
assert '$' not in body and '<!--' not in body
Path('SelfClock_906.html').write_text(html)
