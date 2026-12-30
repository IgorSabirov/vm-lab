from pathlib import Path
import csv,subprocess,json,re
from collections import defaultdict
def data(name):return list(csv.DictReader(open('results/'+name+'.csv')))
def dump(x):return json.dumps(x,separators=(',',':'),ensure_ascii=False)
def options(v,a):return ''.join('<option value="'+s+'"'+(' selected'if a==s else '')+'>'+s+'</option>'for s in v)
z=defaultdict(lambda:defaultdict(list))
for r in data('trace'):
 s=r['sign'];v=z[r['word']][s]
 assert len(v)==int(r['t'])
 v.append([int(r['N']),r['weight'],*[int(r[k])for k in 'a1 a2 a3 b1 b2 b3'.split()],r['full'],r['beforeI'],int(r['delta']),r['pairs_colours']])
assert all(len(u)==92 for d in z.values()for u in d.values())
colors=defaultdict(dict)
for r in data('colours'):
 if r['base']=='7BC':colors[r['word']][r['sign']]=[r[k]for k in ('status','period_or_blocks','kappa','RJ')]
assert len(colors)==36 and all(set(d)=={'-1','1'}for d in colors.values())
walk='''<section><h3>Проверка по тактам</h3><div class="controls"><label>Старт<select id="seed">'''+options(z,'1233')+'''</select></label><label>Подробности<select id="sign"><option value="-1" selected>Назад</option><option value="1">Вперёд</option></select></label></div><figure><div id="plot"></div><figcaption>Длина кольца по тактам. Сплошная линия — вперёд, пунктир — назад.</figcaption></figure><div class="pager"><button type="button" id="back" aria-label="Предыдущий такт">−</button><input type="range" id="tick" min="0" max="91" value="2" aria-label="Номер такта"><button type="button" id="next" aria-label="Следующий такт">+</button></div><div id="stats" class="steps"></div><div id="read" class="data" aria-live="polite"></div><details><summary>Как читать показания</summary><p>Попробуйте 1233 на шагах 0–4 и 25–45, затем 7BC и B7C. Изменение относится к следующему такту. Слова повёрнуты по отдельности для сопоставления. Имена частиц закреплены на старте. В записи 12=31 проходят A₁ и B₂ цветов 3 и 1 соответственно. Веса даны в порядке P_A, P_B, X_A, X_B. R измеряет перенос бита, J — доступную часам информацию о цвете. Определения даны в разделах 2 и 4.</p></details></section>'''
c='''<section><h3>Переименовать цвета в начальном слове</h3><label>36 назначений на тех же трёх вершинах<select id="arrangement">'''+options(sorted(colors),'7BC')+'''</select></label><p id="compare" aria-live="polite"></p><small>Везде одинаковые вес, начальная пространственная взаимная информация и оба распределения цветов. Для циклов показан период с метками до поворота, он может превышать период самой маски.</small></section>'''
text=subprocess.check_output(['pandoc','-f','gfm+raw_html','-t','html5','--wrap=none','REPORT.md'],text=True)
text=text.replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>').replace('<!--WALK-->',walk).replace('<!--COLOUR-->',c)
ids=re.findall('<h2 id="(.*?)"',text)
nav=''.join(f'<a href="#{k}">{i+1} · {v}</a>'for i,(k,v) in enumerate(zip(ids,['Цвет','Связь','Чётность','Доказательство','Прогон','Перестановки','Возмущения','Итог'],strict=True)))
js='const records='+dump(z)+',cases='+dump(colors)+';\n'+Path('code/ui.js').read_text()
out='<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>906 · Цвет и обратная связь</title><style>'+Path('code/style.css').read_text()+'</style></head><body id="top"><nav>'+nav+'</nav><main><noscript><style>section{display:none}</style></noscript>'+text+'<p id="up"><a href="#top">К содержанию ↑</a></p></main><footer>Серия 906 · Воспроизводимый расчёт и доказательства в ReturnLoop_906.zip</footer><script>'+js+'</script></body></html>'
Path('ReturnLoop_906.html').write_text(out)
