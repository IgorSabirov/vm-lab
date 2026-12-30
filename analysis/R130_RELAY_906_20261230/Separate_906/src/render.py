import re,csv,json,subprocess
from pathlib import Path
def load(n):return list(csv.DictReader(open('out/'+n+'.csv')))
def menu(i,title,vs,t):
    return '<label>'+title+'<select id="'+i+'">'+''.join('<option value="'+x+'"'+(' selected'if x==t else '')+'>'+v+'</option>'for x,v in vs)+'</select></label>'
def opts(x):return [(a,a)for a in x]
def pi(w):
    x=[int(v,16)for v in w]
    return ''.join(str(b)for a,b in sorted(((v&1)+((v>>1)&2),((v>>1)&1)+((v>>2)&2))for v in x))
words=sorted(set(r['word']for r in load('observed') if all(len({(int(v,16)>>i&1)+((int(v,16)>>(i+1))&2)for v in r['word']})==3 and all((int(v,16)>>i)&5 for v in r['word'])for i in (0,1))))
assert len(words)==36
tables={str(x['sign'])+x['k']+x['readout']:[x['classes'],x['unique'],round(float(x['H_word']),6),round(float(x['H_pi']),6),x['members'].split(' / ')]for x in load('partitions')}
assert len(tables)==288
panel='<section><h3>Какие слова остаются возможными?</h3><div class="controls">'+menu('word','Выберите старт',opts(words),'6BD')+menu('sign','Направление',[('both','Оба луча'),('+','Вперёд'),('-','Назад')],'both')+menu('depth','Шагов на луч',opts(list('12345678')),'3')+menu('method','Совместное чтение',[(k,t)for k,t in zip('PME PM PE ME P M E D O DME OME LME'.split(),['P + M + E₀₂','P + M','P + E₀₂','M + E₀₂','P','M','E₀₂','D','O','D + M + E₀₂','O + M + E₀₂','|D| + M + E₀₂'])],'PME')+'</div><div id="answer" aria-live="polite"></div><p class="hint">Во всех вариантах M использует один ближайший тик на луч. Число шагов относится к кольцу и моде. O включает длину и взаимную информацию по каждому сдвигу. Для сравнения каналов оставьте 6BD и последовательно исключайте M, P или E₀₂.</p></section>'
body=subprocess.check_output(['pandoc','-f','gfm+raw_html','-t','html5','--wrap=none','REPORT.md'],text=True)
assert '<!--PANEL-->'in body
body=body.replace('<!--PANEL-->',panel).replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>')
ids=re.findall('<h2 id="(.*?)"',body)
nav=''.join(f'<a href="#{i}">{j+1} · {v}</a>'for j,(i,v)in enumerate(zip(ids,['Общий опыт','Прохождения','Опора M1','Мода','M1 и Q7','Итог'],strict=True)))
js='const tables='+json.dumps(tables,separators=(',',':'))+',pi='+json.dumps({w:pi(w)for w in words})+''';
const el=i=>document.getElementById(i), value=i=>el(i).value;
function show(){
 const x=value("word"),[nc,u,h,p,c]=tables[value("sign")+value("depth")+value("method")];
 const matches=c.find(a=>a.split(' ').includes(x)).split(' ');
 const sc=matches.map(w=>'<b>'+w+'</b> → '+pi[w]).join('　');
 el('answer').innerHTML='<p>Кандидаты и их Π</p><div class="names">'+sc+'</div><div class="measure"><span>Классов <b>'+nc+'</b></span><span>Однозначных слов <b>'+u+' из 36</b></span></div><div class="measure"><span>H слова <b>'+h+'</b> бит</span><span>H назначения Π <b>'+p+'</b> бит</span></div>';
 return matches;
}
for(const k of ['word','depth','method','sign'])el(k).addEventListener('change',show);
show();'''
html='''<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>906 · M1, Q7 и собственные часы гибрида</title><style>'''+Path('src/style.css').read_text()+'''</style></head><body id="top"><header>906 &nbsp; / &nbsp; МЕТРОНОМЫ И ЦВЕТ</header><nav>'''+nav+'''</nav><main><noscript><style>section{display:none}</style></noscript>'''+body+'''<p><a href="#top">К содержанию ↑</a></p></main><footer>Серия 906 · Код и данные в Separate_906.zip</footer><script>'''+js+'''</script></body></html>'''
Path('Separate_906.html').write_text(html)
