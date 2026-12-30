from pathlib import Path
import subprocess,re
def select(id,title,options,initial):
    return '<label>'+title+'<select id="'+id+'">'+''.join('<option value="'+k+'"'+(' selected'if initial==k else '')+'>'+v+'</option>'for k,v in options)+'</select></label>'
panel='<section><h3>Поменяйте место третьего прибора</h3><div class="controls">'
panel+=select('pool','Входы',[('36','36 сбалансированных'),('729','Все 729')],'36')
panel+=select('word','Старт',[('7BC','7BC')],'7BC')
panel+=select('sign','Направление',[('both','Оба луча'),('+','Вперёд'),('-','Назад')],'both')
panel+=select('depth','Шагов на луч',[(str(n),str(n))for n in [*range(1,13),16,19,25]],'2')
panel+=select('how','Показания по порядку',[('old','M1, D / E₀₂'),('mix0','D / E₀₂ / Y₀'),('mix1','D / E₀₂ / Y₁'),('mix2','D / E₀₂ / Y₂'),('DE','D / E₀₂'),('DY','D / Y₂'),('EY','E₀₂ / Y₂'),('pure','D / E₀₂ / E₁₀'),('T','T₀₀ T₁₁ T₂₂'),('Y','Y₀ Y₁ Y₂'),('F','Три разные маски'),('Z','Z₀ Z₁ Z₂')],'mix2')
panel+='</div><div id="answer" aria-live="polite"></div><p class="hint">Такты идут от выбранной границы наружу. У Z знаки −, 0, + обозначают −1, 0, 1. У T совмещения снимаются перед I на каждом луче. M1 доступен только на 36 стартах. В режиме 729 при переходе от M1 включается Z.</p></section>'
body=subprocess.check_output(['pandoc','-f','gfm+raw_html','-t','html5','--wrap=none','REPORT.md'],text=True)
assert '<!--PANEL-->'in body
body=body.replace('<!--PANEL-->',panel).replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>')
nav=''.join(f'<a href="#{k}">{v}</a>'for k,v in zip(re.findall('<h2 id="(.*?)"',body),['Три места','Геометрия','Полный срез','Границы','Проверка'],strict=True))
script='const records='+Path('out/display.json').read_text().strip()+';\n'+Path('src/ui.js').read_text()
html='''<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>906 · Три показания одного гибрида</title><style>'''+Path('src/style.css').read_text()+'''</style></head><body id="top"><header>СЕРИЯ 906 &nbsp; / &nbsp; НАБЛЮДАЕМОСТЬ</header><nav>'''+nav+'''</nav><main><noscript><style>section{display:none}</style></noscript>'''+body+'''<p><a href="#top">К содержанию ↑</a></p></main><footer>Серия 906 · Исходные тексты и таблицы в Gauges_906.zip</footer><script>'''+script+'''</script></body></html>'''
Path('Gauges_906.html').write_text(html)
