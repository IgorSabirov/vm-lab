from pathlib import Path
import re,subprocess
body=subprocess.check_output(['pandoc','-f','gfm+raw_html+tex_math_dollars','-t','html5','--mathml','--wrap=none','REPORT.md'],text=True)
assert '<!--PANEL-->'in body
panel='''<section id="view"><h3>Три кольца на одном шаге</h3>
<div class="controls"><label>Блок k <select id="k"><option>0</option><option>1</option><option>2</option><option>5</option><option>10</option></select></label>
<label>Обход <select id="dir"><option value="-1">Назад</option><option value="1">Вперёд</option></select></label>
<button id="merge">К слиянию</button></div>
<p id="caption"></p>
<div class="line"><button id="prev" aria-label="Предыдущий шаг">−</button><input type="range" id="j" min="0" max="12" value="8" aria-label="Номер такта"><button id="next" aria-label="Следующий шаг">+</button><b id="tick"></b></div>
<div id="strips" aria-hidden="true"></div>
<p class="hint">◆ Прохождение E на каждом кольце. Вертикальная отметка показывает текущий шаг.</p>
<div class="scroll"><table class="signals"><thead><tr><th>x / y</th><th>D</th><th>Y<sub>U</sub></th><th>E<sub>MV</sub></th><th>A<sub>V</sub></th><th>B<sub>V</sub></th><th>Центр</th></tr></thead><tbody id="grid"></tbody></table></div>
<p id="status" aria-live="polite"></p>
<details><summary>Маски на входе I при выбранном обходе</summary><pre id="words"></pre></details>
<p class="hint">Вперёд и назад показаны два обхода одного участка. При смене знака сохраняется событие. q отсчитывается от начала обратного блока, j от начала выбранного обхода. Столбцы A и B показывают цвета пары V. Центр показан со стороны одной вершины, на выходе обратного I и входе прямого I. Последние три столбца служат для проверки.</p></section>'''
body=body.replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>').replace('<!--PANEL-->',panel)
nav=''.join(f'<a href="#{i}">{v}</a>'for i,v in zip(re.findall('<h2 id="(.*?)"',body),['Три роли','Опыт','Закон','Два луча','Смена роли','Проверка'],strict=True))
js='const panels='+Path('out/panel.json').read_text().strip()+';\n'+Path('src/ui.js').read_text()
style=Path('src/style.css').read_text()
Path('Roles_906.html').write_text('''<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>906 · Как перестройка даёт паре имя</title><style>'''+style+'''</style></head><body id="top"><header>СЕРИЯ 906 &nbsp; / &nbsp; ДИНАМИЧЕСКАЯ ГЕОМЕТРИЯ</header><nav>'''+nav+'''</nav><main><noscript><style>section{display:none}</style></noscript>'''+body+'''<p><a href="#top">К началу ↑</a></p></main><footer>Серия 906 · 29 декабря 2026 · Расчёт и сертификаты в Roles_906.zip</footer><script>'''+js+'''</script></body></html>''')
