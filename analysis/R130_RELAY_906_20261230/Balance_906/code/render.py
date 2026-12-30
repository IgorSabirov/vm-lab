"""Build a standalone reader from the certified CSV and the Russian report."""
from pathlib import Path
import csv,json,re,subprocess
def read(name):
    return list(csv.DictReader(open(name,encoding='utf8')))
def dump(v):return json.dumps(v,separators=(',',':'),ensure_ascii=False)
def options(lst,sel):
    return ''.join('<option value="'+v+'"'+(' selected'if v==sel else '')+'>'+v+'</option>'for v in lst)
def select(label,id_,values,default):
    return f'<label>{label}<select id="{id_}">'+options(values,default)+'</select></label>'
html=subprocess.check_output(['pandoc','-f','gfm+raw_html','-t','html5','--wrap=none','REPORT.md'],text=True)
html=html.replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>')
labels=['Каналы','Опыт с парой','Минимум','Доказательство','Два луча','Выбор закона','Один бит','Вывод']
nav=''.join(f'<a href="#{k}">{i+1} · {v}</a>' for i,(k,v)in enumerate(zip(re.findall('<h2 id="([^"]+)"',html),labels,strict=True)))
data={}
for v in read('intersection/data/families.csv'):
    if int(v['N'])<7 or v['law']=='R':continue
    key=v['N']+':'+v['load']+':'+v['law']
    r=data.setdefault(key,{}).setdefault(v['u']+v['v'],[v['word'],'',''])
    r[1 if v['sign']=='1'else 2]=v['register']
assert len(data)==192 and all(len(v)==4 and all(all(a)for a in v.values())for v in data.values())
pr='<section><h3>Журнал одной пары</h3><div class="controls">'+select('Нагрузка','family',['1222','2222'],'2222')+select('Длина N','size',list(map(str,range(7,23))),'7')+select('Закон','model',list('GFYVXS'),'G')+'</div>'
pr+='<div class="scroll"><table><thead><tr><th>uv</th><th>Слово</th><th>E вперёд</th><th>E назад</th></tr></thead><tbody id="pr"></tbody></table></div><small>1 означает прохождение. Выделен последний такт. Каждая строка начинается с одной и той же подготовки для обоих направлений.</small><p id="px" aria-live="polite"></p></section>'
sectors={x['load']:x for x in read('laws/blind.csv')}
sel={x['load']:x for x in read('laws/selections8.csv')}
scan={x['load']:x for x in read('results/loads.csv')if x['n']=='8'}
assert len(sectors)==147 and sectors.keys()==sel.keys()==scan.keys()
data2={}
for k,r in sectors.items():
    x=sel[k];o=scan[k]
    assert (int(o['O_past'])*int(o['O_future'])==0)==(x['reason']=='G_excluded')
    data2[k]=[r['law1'],r['past1'],r['future1'],r['law2'],r['past2'],r['future2'],x['loop'],x['x'],x['y'],o['O_past'],o['O_future'],o['OZ_past'],o['OZ_future'],o['words'],o['classes']]
ls='<section><h3>Все 147 распределений при N=K=8</h3>'+select('Веса в порядке P_A, P_B, X_A, X_B','weights',sorted(sectors),'2222')
ls+='<p id="lv" aria-live="polite"></p><div class="scroll"><table><thead><tr><th>Таблица</th><th>Прошлое</th><th>Будущее</th></tr></thead><tbody id="answers"></tbody></table></div><p id="g"></p><p id="gz"></p><small>Если есть несколько ответов, показаны два подтверждённых. Окна включают исходную маску в виде профиля. Код таблицы задаёт выходы L для масок от 0 до F.</small></section>'
html=html.replace('<!--PAIR-->',pr).replace('<!--LAWS-->',ls)
tr=read('results/triple.csv')
from collections import Counter
fig={}
for mode in ['Все','Только 1 и 3']:
 for obs,fields in [('Φ и V',('phase','colourA','colourB')),('Φ и F',('phase','fastB')),('V и F',('colourA','colourB','fastB')),('Φ, V и F',('phase','colourA','colourB','fastB'))]:
    c=Counter()
    for r in tr:
        if r['first']!='0104A1A4' or r['sign']!='1':continue
        if mode!='Все'and '2'in (r['colourA'],r['colourB']):continue
        c[tuple(r[f]for f in fields),r['target']]+=int(r['multiplicity'])
    rows=[[' · '.join(v),c[v,'1'],c[v,'0']]for v in sorted({v for v,t in c})]
    assert all(x==y or x*y==0 for v,x,y in rows)
    fig[mode+':'+obs]=rows
ts='<section><h3>Какие показания различают два старта</h3><p>0104A1A4 и 01058185, прямой ход. Оба класса включают повороты и отражения с обменом портов.</p><div class="controls">'+select('Контакты','slice',['Все','Только 1 и 3'],'Только 1 и 3')+select('Показывать','obs',['Φ и V','Φ и F','V и F','Φ, V и F'],'Φ, V и F')+'</div>'
ts+='<p id="amount" aria-live="polite"></p><div class="scroll"><table><thead><tr><th>Показания</th><th>W=1</th><th>W=0</th></tr></thead><tbody id="outcomes"></tbody></table></div><small>Цвета V записаны двумя цифрами в порядке A, B. Жирным выделено число случаев в строке с однозначным ответом.</small></section>'
html=html.replace('<!--TRIPLE-->',ts)
js='const readings='+dump(fig)+',pairs='+dump(data)+',laws='+dump(data2)+';\n'+Path('code/ui.js').read_text()
out='<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>906 · Почему 2222</title><style>'+Path('code/style.css').read_text()+'</style></head><body id="top"><nav>'+nav+'</nav><main><noscript><style>section{display:none}</style></noscript>'+html+'<p id="up"><a href="#top">К содержанию ↑</a></p></main><footer>Серия 906 · Измерения на обратимом кольце · Код и полные таблицы в Balance_906.zip</footer><script>'+js+'</script></body></html>'
Path('Balance_906.html').write_text(out)
