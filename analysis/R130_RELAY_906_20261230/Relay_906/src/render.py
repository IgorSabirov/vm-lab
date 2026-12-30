from pathlib import Path
import re,subprocess
body=subprocess.check_output(['pandoc','-f','gfm+raw_html+tex_math_dollars','-t','html5','--mathml','--wrap=none','REPORT.md'],text=True)
assert '<!--PANEL-->'in body
panel='''<section id="view"><h3>Перенос тройки по тактам</h3>
<p class="hint">Три старта длины 21. Оба направления идут от одного и того же начального состояния каждого кольца.</p>
<div class="controls"><label>Ход <select id="sign"><option value="-1">Назад</option><option value="1">Вперёд</option></select></label>
<button id="early">Первое различие 31</button><button id="mark">К делению при j = 10 назад</button></div>
<div class="line"><button id="prev" aria-label="Предыдущий шаг">−</button><input type="range" id="j" min="0" max="69" value="10" aria-label="Такт"><button id="next" aria-label="Следующий шаг">+</button><b id="tick"></b></div>
<div class="scroll"><table class="grid"><thead><tr><th>d</th><th>D</th><th>Y₂</th><th>31</th><th>13</th><th>Троек A / B</th><th>Вход I</th></tr></thead><tbody id="data"></tbody></table></div>
<p id="message" aria-live="polite"></p>
<div id="tracks"></div>
<p class="hint">В дорожках отмечены контакты на входе I. Сравниваются по отдельности два варианта одного третьего выхода. Число троек и входы перестройки даны для сверки. Ползунок меняет только просмотр.</p>
<details><summary>Маски колец и времена срабатываний от начала</summary><pre id="values"></pre></details></section>'''
body=body.replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>').replace('<!--PANEL-->',panel)
nav=''.join(f'<a href="#{i}">{v}</a>'for i,v in zip(re.findall('<h2 id="(.*?)"',body),['Роль','Трит','Зазоры','Поправка','Предел','Контроли'],strict=True))
js='const panels='+Path('out/panel.json').read_text().strip()+';\n'+Path('src/ui.js').read_text()
style=Path('src/style.css').read_text()
Path('Relay_906.html').write_text('''<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>906 · Передача роли и три канала</title><style>'''+style+'''</style></head><body id="top"><header>СЕРИЯ 906 &nbsp; / &nbsp; ДИНАМИЧЕСКАЯ ГЕОМЕТРИЯ</header><nav>'''+nav+'''</nav><main><noscript><style>section{display:none}</style></noscript>'''+body+'''<p><a href="#top">К началу ↑</a></p></main><footer>Серия 906 · 30 декабря 2026 · Расчёт и сертификаты в Relay_906.zip</footer><script>'''+js+'''</script></body></html>''')
