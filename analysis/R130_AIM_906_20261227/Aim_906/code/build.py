"""Offline report builder. Pandoc, MathML and responsive diagram with numeric cell labels."""
from pathlib import Path
import csv,subprocess,re
root=Path(__file__).resolve().parents[1]
body=subprocess.run(['pandoc','-f','markdown+raw_html','-t','html5','--mathml','--wrap=none'],input=(root/'REPORT.md').read_text(),text=True,capture_output=True,check=True).stdout
body=re.sub(r'<colgroup>.*?</colgroup>','',body,flags=re.S)
body=body.replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>')
css="""
*{box-sizing:border-box}html{background:#fafaf8;color:#152f43}body{margin:0;font:17px/1.58 system-ui,Arial,sans-serif}
main{max-width:870px;padding:0 30px 56px;margin:auto}header{padding:18px 0 25px;border-top:6px solid #123d61;display:flex;justify-content:space-between;gap:8px;align-items:center;color:#305879;font-size:.78rem;font-weight:700;letter-spacing:.05em}
h1,h2,h3{line-height:1.18;text-wrap:balance;color:#102f4c}h1,h2{font-family:Georgia,"Times New Roman",serif}h1{font-size:clamp(2.05rem,6vw,3.45rem);letter-spacing:-.028em;margin:.25em 0 .5em}h1+p{font-size:1.11em}
h2{margin-top:1.85em;font-size:clamp(1.56rem,4vw,2.14rem)}h3{margin-top:1.65em;font-size:1.16em}
p,li{overflow-wrap:anywhere}strong{color:#103557}code{font-size:.94em;color:#204f78}math{font-size:1.07em}math[display=block]{display:block;text-align:center;margin:12px auto;max-width:100%;overflow:auto hidden;padding:8px 0;color:#073960}
.scroll{max-width:100%;overflow:auto;margin:18px 0}table{border-collapse:collapse;width:100%;font-size:.92rem;line-height:1.4;font-variant-numeric:tabular-nums}th,td{border-bottom:1px solid #c9d7df;vertical-align:top;padding:10px 12px}th{background:#e7eff5;text-align:left}td{background:white}tr:nth-child(even) td{background:#f6f9fb}
figure{margin:28px 0;padding:16px 18px;border:1px solid #c0d1db;background:#eef4f8;border-radius:10px}
.panels{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:12px}article{border-radius:8px;background:white;padding:13px}
article h3{font-size:1rem;margin:0 0 12px}article small{font-size:.84rem}figcaption{margin-top:12px;font-size:.9rem}
.grid{display:grid;grid-template-columns:minmax(50px,1.25fr) repeat(3,1fr);gap:6px;text-align:center;align-items:center;width:100%}
.grid small,.grid span,.grid b{display:block;min-width:0}.grid small{text-align:left}.grid b{border-radius:4px;padding:7px 0;color:white;font:700 1.14rem/1.18 monospace}.c1{background:#174872}.c2{background:#9f480f}.grid .c3{background:#e8edf0;color:#20394b;border:1px dashed #687e8e}
article footer{padding:12px 0 0;font-size:.9rem;font-weight:650}
@media(max-width:660px){main{padding:0 15px 42px}body{font-size:16px}header{font-size:.68rem}.panels{grid-template-columns:1fr}figure{padding:12px}td,th{padding:8px}table{font-size:.86rem}math{font-size:1.02em}}
@media print{body{font-size:10pt}.scroll{overflow:visible}th,td{font-size:9pt;min-width:0;padding:5px}article,figure,tr{break-inside:avoid}h2,h3{break-after:avoid}.grid b{color:black;border:1px solid #8494a2}}
"""
css+="""
#lab{border:1px solid #becdd8;padding:18px 20px 20px;border-radius:14px;background:#ecf3f7;margin-top:1.6em}
#lab h3{margin:0 0 8px}#lab p{font-size:.91rem;margin:.4em 0 .75em}
.sims{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr);gap:20px;align-items:center}
.pickers{display:grid;grid-template-columns:1fr 1fr;gap:10px;margin-bottom:15px}label{font-size:.83rem;font-weight:600;display:block}
select,button{border:1px solid #92aab9;background:white;border-radius:7px;color:#0e3454;font:inherit;padding:9px;width:100%}button{cursor:pointer}button:disabled{opacity:.45;cursor:auto}select{margin-top:4px;font-size:.92rem}
svg{width:100%;min-width:0;max-width:430px;display:block;margin:auto;background:white;border-radius:8px}svg text{font-family:system-ui,sans-serif;text-anchor:middle}
#result{font-size:.93rem;font-variant-numeric:tabular-nums}#decision{background:white;border-left:4px solid #235f81;padding:10px 12px;border-radius:4px}
.steps{display:grid;grid-template-columns:45px 1fr 45px;gap:8px;align-items:center}input[type=range]{width:100%;accent-color:#1c5b81}
#stamp{font-weight:650;font-size:1.02rem}nav{display:flex;flex-wrap:wrap;gap:4px 15px;font-size:.82rem;padding:12px 0;border-top:1px solid #c7d4dd;border-bottom:1px solid #c7d4dd}
a{color:#144d77;text-underline-offset:3px}h2{scroll-margin:12px}header{padding-bottom:8px}h1{font-size:clamp(1.92rem,6vw,3.05rem)}
main{max-width:925px}h3{line-height:1.29}math[display=block]{padding:12px 3px;max-width:100%;overflow-x:auto;overflow-y:hidden}
@media(max-width:680px){.sims{grid-template-columns:1fr;gap:12px}#lab{padding:13px 12px}.pickers{grid-template-columns:minmax(0,1fr) minmax(0,1fr)}select{font-size:.84rem;min-width:0;padding:7px 4px}#lab p{font-size:.87rem}.pickers label:nth-child(4){grid-column:1/-1}.pickers label:nth-child(3){grid-column:1/-1}.steps button{min-height:42px}}
@media print{#lab,nav{display:none}}
"""
options='<option value="-1">Без замены</option>'+''.join(f'<option value="{i}">Цвет {i}</option>' for i in range(4))
demo=f"""<section id="lab" hidden><h3>Лаборатория · тор 5 × 5</h3>
<p>Каждая цифра — полный цвет клетки. R и Q — два исходных места, M — посредник. Попробуйте поменять первый вход, затем отключить операцию. В обратном ходе оба слоя меняются местами во всём начальном поле. Названия замен соответствуют цифрам на экране.</p>
<div class="pickers">
<label>Входы до обмена слоёв<select id="pair"><option>11</option><option>12</option><option selected>21</option><option>22</option></select></label>
<label>Ход<select id="sign"><option value="1">Прямой</option><option value="-1">Обратный</option></select></label>
<label>Замена M на шаге 6<select id="clamp">{options}</select></label>
<label>Операция в R с 7 на 8<select id="force"><option value="-1">По закону</option><option value="0">Отключить</option><option value="1">Включить</option></select></label>
<label>Замена R после 8<select id="kick">{options}</select></label>
<label style="align-self:end"><button id="reset">Убрать вмешательства</button></label>
</div>
<div class="sims"><svg id="field" role="img" aria-label="Тор из 25 клеток" viewBox="0 0 294 294"></svg><div aria-live="polite">
<div id="stamp"></div><div class="steps"><button id="prev" aria-label="К началу">←</button><input id="t" type="range" min="0" max="16" value="8" step="1" aria-label="Пройдено шагов"><button id="next" aria-label="Дальше">→</button></div><p id="result"></p><p id="decision"></p></div></div></section>"""
assert '<!--DEMO-->' in body
body=body.replace('<!--DEMO-->',demo)
nav=[]
for i,txt in enumerate(['Поправка','Причина','Повтор','Масштаб','Бит памяти','Зазор','Время','Вывод'],1):
    nav.append(f'<a href="#a{i}">{txt}</a>')
    body,n=re.subn(f'<h2[^>]*>{i}\\.',f'<h2 id="a{i}">{i}.',body)
    assert n==1,(i,n)
css+=".appendix{margin:15px auto;border-top:1px solid #9eafbe;padding:10px 0}summary{color:#163f5c;cursor:pointer;font-weight:650}pre{overflow:auto}td:first-child{font-weight:500}h4{margin-bottom:0}#decision{font-weight:600}button{font-size:.9rem}"
extra=''
for title,p in [('A · Совместимость сроков','witness_sync/SYNC.md'),('Б · Поиск чтения бита','gate_rho/RHO.md'),('В · Проверка слияний','gap_goal/GAP_GOAL.md'),('Г · Ориентация снимков','turn_arrow/arrow.md')]:
    raw=(root/p).read_text()
    raw=raw[raw.index('\n')+1:]
    frag=subprocess.run(['pandoc','-f','gfm+tex_math_dollars','-t','html5','--mathml','--wrap=none','--shift-heading-level-by=1'],input=raw,text=True,capture_output=True,check=True).stdout
    frag=re.sub(r'<colgroup>.*?</colgroup>','',frag,flags=re.S).replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>')
    extra+='<details class="appendix"><summary>'+title+'</summary>'+frag+'</details>'
js=(root/'code/demo.js').read_text()
page=f"""<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>906 · От отношения к коррекции</title><style>{css}</style></head><body><main><header><span>906 &nbsp; / &nbsp; ОБРАТИМЫЕ СИСТЕМЫ</span><span>27.12.2026</span></header><nav>{''.join(nav)}</nav>{body}<h2>Технические приложения</h2>{extra}</main><script>{js}</script></body></html>"""
assert page.count('id="lab"')==1 and '<script src' not in page
(root/'Aim_906.html').write_text(page)
