from pathlib import Path
import csv,json,re,subprocess,math
from fractions import Fraction
def table(n):return list(csv.DictReader(open('results/'+n+'.csv')))
def select(name,label,vals,default):
 return '<label>'+label+'<select id="'+name+'">'+''.join('<option value="'+k+'"'+(' selected'if k==default else '')+'>'+name+'</option>'for k,name in vals)+'</select></label>'
def opt(k):return [(w,w)for w in k]
def dump(x):return json.dumps(x,ensure_ascii=False,separators=(',',':'))
tr={};pi={};series={};oid={}
for row in table('pair22'):
    series[row['word']]=[[int(x)for x in row[k].split()]for k in ['negative','positive']]
for row in table('classify'):pi[row['word']]=row['phi']
for row in table('traces'):
    w=row['word'];s=row['sign']
    if w not in tr:tr[w]={'1':[],'-1':[]}
    a=tr[w][s];assert len(a)==int(row['t'])
    o=row['next_O_ratio'];n=int(row['nextN']);u=oid.setdefault(o,len(oid))
    ob=[math.log2(n)+math.log2(Fraction(v))/n for v in o.split(',')]
    c=row['E_colours'].split()
    a.append(dict(E=' '.join(v[:2] for v in c),T=' '.join(re.findall('..',row['T'])),g=' '.join(v[:2]+'·'+str(int('3'in v[3:]))for v in c),N=n,O=u,I=' '.join(f'{x:.2f}'for x in ob),M=len(c),v=row['full_colours']))
assert len(tr)==36 and len(series)==729 and all(len(v)==12 for w in tr.values()for v in w.values())
first='''<section><h3>Один датчик · A₂B₂</h3><div class="controls">'''+select('one','Скрытое слово',opt(['7BC','B7C']),'B7C')+select('scope','Набор',opt(['729','36']),'729')+select('neg','До среза',opt('123'),'2')+select('pos','После',opt('123'),'2')+select('diff','Сохранить',[('0','Времена'),('1','Интервалы'),('2','Вторые разности')],'0')+'''</div><div id="chart"></div><div id="summary" aria-live="polite"></div><p class="hint">На оси показан исходный сигнал в тактах. Декодер получает только выбранные данные. Пунктир отделяет прошлое от будущего. При двух отметках вторая разность отсутствует.</p></section>'''
second='''<section><h3>Что удаётся восстановить среди 36 слов</h3><div class="controls">'''+select('seed','Исходный образец',opt(['7BC','B7C','6BD','9E7','3DE','6F9']+sorted(set(tr)-set(['7BC','B7C','6BD','9E7','3DE','6F9']))),'7BC')+select('sign','Время',[('pm','Оба знака'),('1','Вперёд'),('-1','Назад')],'pm')+select('read','Измерение',[('E','Прохождения E'),('T','Совмещения T'),('ET','E и T'),('M','Число E без имён'),('N','Длина'),('O','Профиль O'),('EO','E и профиль O'),('E2O','02, 10 и профиль O'),('P','Только E₂₂'),('g','E и наличие 3')],'E')+select('h','Тактов на знак',opt([str(i)for i in range(1,13)]),'2')+'''</div><div id="answer" aria-live="polite"></div><div id="signals"></div><p class="hint">В столбце сигнала ij означает пару, ij·v добавляет к ней бит v. Профиль O и длина берутся после шага. Значения в битах округлены только при показе. Справа выводятся цвета полного среза перед шагом, общие для всех оставшихся вариантов. Знак ? отмечает неопределённое значение.</p></section>'''
body=subprocess.check_output(['pandoc','-f','gfm+raw_html','-t','html5','--wrap=none','REPORT.md'],text=True)
for k,x in [('SINGLE',first),('PANEL',second)]:
    assert '<!--'+k+'-->'in body
    body=body.replace('<!--'+k+'-->',x)
body=body.replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>')
ids=re.findall('<h2 id="(.*?)"',body)
nav=''.join(f'<a href="#{i}">{j+1} · {v}</a>'for j,(i,v) in enumerate(zip(ids,['Одна пара','Механизм','Информация','Тройки','Обращение','Перебор','Предел','Биты','Вывод'],strict=True)))
js='const series='+dump(series)+',tr='+dump(tr)+',pi='+dump(pi)+';\n'+Path('code/ui.js').read_text()
html='''<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>906 · Цвет по часам одной пары</title><style>'''+Path('code/style.css').read_text()+'''</style></head><body id="top"><header>906 &nbsp; / &nbsp; ДИНАМИЧЕСКИЕ КОЛЬЦА</header><nav>'''+nav+'''</nav><main><noscript><style>section{display:none}</style></noscript>'''+body+'''<p><a href="#top">Вернуться к содержанию ↑</a></p></main><footer>Серия 906 · Код, данные и доказательства в ColourClock_906.zip</footer><script>'''+js+'''</script></body></html>'''
Path('ColourClock_906.html').write_text(html)
