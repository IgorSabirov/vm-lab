from pathlib import Path
import re,subprocess
body=subprocess.check_output(['pandoc','-f','gfm+raw_html','-t','html5','--wrap=none','REPORT.md'],text=True)
assert '<!--PANEL-->'in body
panel='''<section><h3>По тактам с неподвижным E₀₂</h3>
<div class="controls">
<label>Старт<select id="word"><option>130320</option><option>41BA209</option><option>6015728</option><option>FCC</option><option>6129</option><option>7BC</option><option>3312</option></select></label>
<label>Ход<select id="direction"><option value="-">Назад</option><option value="+">Вперёд</option></select></label>
<label>Первое имя B<select id="bias"><option value="0">b = 0</option><option value="1">b = 1</option><option value="2">b = 2</option></select></label></div>
<div class="line"><button id="back" aria-label="На такт раньше">−</button><input id="when" aria-label="Номер шага на луче" type="range" min="0" max="95" value="43"><button id="next" aria-label="На такт позже">+</button><b id="tick">43</b></div>
<p id="reference"></p>
<div class="scroll"><table class="pulseTable"><thead><tr><th>j</th><th>D</th><th>Y₂</th><th>E₀₂</th><th>Пара A₀</th><th>Цвет A₀</th><th>Действия I</th></tr></thead><tbody id="window"></tbody></table></div>
<p id="status" aria-live="polite"></p>
<p class="hint">Сдвиг b изменяет подписи B во всём опыте. На кольцах 4+4 используется исходная нумерация. Точка означает отсутствие прохождения A₀. Два последних столбца показывают внутреннее состояние для сверки. D всегда дан по прямой хронологии, действия I показаны по ходу расчёта. Доступны первые 96 шагов.</p></section>'''
body=body.replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>').replace('<!--PANEL-->',panel)
nav=''.join(f'<a href="#{i}">{v}</a>'for i,v in zip(re.findall('<h2 id="(.*?)"',body),['Зеркальная пара','Трит','Механизм','Перебор','Стрела','Граница'],strict=True))
js='const panels='+Path('out/display.json').read_text().strip()+';\n'+Path('src/ui.js').read_text()
style=Path('src/style.css').read_text()+''' section .line{display:flex;align-items:center;gap:10px;margin:1em 0}#when{flex:1;min-width:0;accent-color:#834300}.line button{font-size:21px;width:37px;height:37px;background:white;border:1px solid #894519;border-radius:6px;color:#172e50;cursor:pointer}#tick{min-width:29px}#reference{font:15px ui-monospace,monospace}.pulseTable{background:white}.pulseTable tr.now{background:#ffdd98;font-weight:700}.pulseTable .pulse{color:white;background:#163961;font-weight:700}.pulseTable td,.pulseTable th{min-width:32px;text-align:center;font-size:15px;padding:6px 7px}.pulseTable td:last-child{min-width:122px;text-align:left}.pulseTable td:last-child{font:14px ui-monospace,monospace}.pulseTable td{font-variant-numeric:tabular-nums}#status{min-height:3em;font-weight:650}.hint{line-height:1.35}pre{overflow:auto;background:#f4f7fa;padding:9px}code{font-family:ui-monospace,monospace}#top header{letter-spacing:.085em} h2{scroll-margin:12px}@media(max-width:560px){.pulseTable td,.pulseTable th{min-width:25px;font-size:13px;padding:5px 4px}.pulseTable td:last-child{min-width:88px;font-size:12px}}'''
Path('Endogenous_906.html').write_text('''<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>906 · Трит в момент прохождения</title><style>'''+style+'''</style></head><body id="top"><header>СЕРИЯ 906 &nbsp; / &nbsp; АРРИГИ · ВЛАСОВ · ИМЕННЫЕ МЕТРОНОМЫ</header><nav>'''+nav+'''</nav><main><noscript><style>section{display:none}</style></noscript>'''+body+'''<p><a href="#top">К началу ↑</a></p></main><footer>Серия 906 · 29 декабря 2026 · Расчёт и сертификаты в Endogenous_906.zip</footer><script>'''+js+'''</script></body></html>''')
