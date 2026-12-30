"""Build the optional offline report with Pandoc and standard Python."""
import subprocess, re, csv, json
from pathlib import Path
from html import escape
base=Path(__file__).resolve().parents[1]
def get(p):
    return list(csv.DictReader((base/p).open()))
txt=subprocess.check_output(['pandoc','-f','gfm','-t','html5','--wrap=none',str(base/'REPORT.md')],text=True)
txt=txt.replace('<table','<div class="grid"><table').replace('</table>','</table></div>')
txt=re.sub(r'<colgroup>.*?</colgroup>','',txt,flags=re.S)
txt=re.sub(r'<h2 id="(\d)-[^"]*">',r'<h2 id="s\1">',txt)
txt=txt.replace('</h1>', '''</h1><nav><a href="#s1">Основа</a><a href="#s4">Коэффициенты</a><a href="#s5">Отбор правила</a><a href="#s6">Чтение цвета</a><a href="#s7">Две ветви</a><a href="#s9">Проверка</a></nav>''')
txt=txt.replace('<!-- BLOCKS -->','''<section id="calc"><div class="tag">01 &nbsp; / &nbsp; Доказанные продолжения</div>
<h3>Что меняется при замене закона</h3><div class="row"><label>Кольцо <select id="ring"></select></label>
<label>Ход <select id="dir"><option value="1">Вперёд</option><option value="-1">Назад</option></select></label></div>
<div id="rates" aria-live="polite"></div><small>Д и С обозначают деления и слияния. J учитывает все пары. Приведён один блок каждой ветви. Длительности блоков различаются.</small></section>''')
txt=txt.replace('<!-- SELECT -->','''<section><div class="tag">02 &nbsp; / &nbsp; Проверка условий</div><h3>Какие правила остаются</h3>
<p>Исходный набор здесь ограничен 36 симметричными парами перестановок. Снимите условие, чтобы вернуть альтернативы.</p>
<div id="floors"></div><div id="laws" aria-live="polite"></div><small>В каждой паре код слева задаёт образы 1, 2, 3 на свободном порту, справа при встрече. Например, 213 означает обмен первых двух цветов.</small></section>''')
txt=txt.replace('<!-- HIDDEN -->','''<section><div class="tag">03 &nbsp; / &nbsp; Первая цветовая отметка</div><h3>Что видят прямые часы G</h3>
<div class="row"><label>Символ x <select id="one"><option>1</option><option>5</option></select></label><label>Символ y <select id="two"><option>5</option><option>1</option></select></label><label>Фрагментов d <input type="number" id="size" value="4" min="1" max="100" step="1"></label></div>
<div id="readout" aria-live="polite"></div><small>Символы выбираются для одного фрагмента. Остальные выбираются независимо. Формулы относятся к всей равномерной подготовке.</small></section>''')
css="""
:root{--ink:#16283f;--accent:#164cb2;--light:#e9f0fb;--gold:#91410e;--rule:#d6deea;--body:#f5f7fb}*{box-sizing:border-box}
html{scroll-padding-top:1rem}body{background:var(--body);margin:0;color:var(--ink);font:17px/1.58 system-ui,-apple-system,Segoe UI,Arial,sans-serif}
main{max-width:940px;padding:42px clamp(16px,5vw,68px) 66px;background:white;margin:auto;border-top:7px solid var(--accent)}
h1,h2,h3{line-height:1.14;letter-spacing:-.025em;text-wrap:balance}
h1{font-family:Georgia,serif;font-size:clamp(32px,6.2vw,58px);margin:0 0 22px}
h2{margin:2.1em 0 .7em;font-size:clamp(23px,4vw,32px);padding-top:1em;border-top:1px solid var(--rule)}
h3{font-size:clamp(19px,3vw,23px);margin:1.5em 0 .7em}p{margin:1em 0}a{color:var(--accent);text-decoration-thickness:1px;text-underline-offset:.2em}
nav,.row{display:flex;flex-wrap:wrap;align-items:center;gap:8px 14px}nav{font-size:.88em;margin:20px 0}li{margin:.55em 0}ol,ul{padding-left:1.35em}
blockquote,section{margin:1.3em 0;padding:16px 20px;background:var(--light);border-left:4px solid var(--accent)}
blockquote p{margin:0}blockquote{font-size:1.07em}code{font-size:.9em;color:#143764;background:#eff3f9;padding:1px 4px;border-radius:3px;overflow-wrap:anywhere}
.grid{overflow:auto;margin:1.25em 0;border:1px solid var(--rule);border-radius:8px}
table{border-collapse:collapse;min-width:100%;font-variant-numeric:tabular-nums;line-height:1.35;font-size:.9em;table-layout:auto}
th,td{padding:10px 12px;vertical-align:top;text-align:left}th{color:#fff;background:var(--ink);font-weight:580}
td{border-top:1px solid var(--rule)}tr:nth-child(even){background:#f5f8fc}
section{border-left:0;background:#f2f6fd;border:1px solid #d1dcf3;border-radius:12px;padding:clamp(12px,3vw,24px)}
section h3{margin:.5em 0}section p{margin:.5em 0}section .grid{background:white;margin:12px 0}
.tag{color:var(--accent);font-size:12px;text-transform:uppercase;letter-spacing:.105em;font-weight:760}
small{display:block;font-size:.85em;color:#425976;margin-top:.6em}
select,input{font-size:16px;border:1px solid #b2c4de;background:white;color:var(--ink);padding:8px;border-radius:6px;accent-color:var(--accent);font-family:inherit}select,input,label{cursor:pointer}
label{font-size:.92em}input[type=checkbox]{width:17px;height:17px;vertical-align:middle;margin-right:8px}input[type=number]{width:78px}
#floors label{display:block;padding:5px 0}#laws,#readout{border-top:1px solid #bdcde8;margin-top:12px;padding-top:8px}
.chips{display:flex;flex-wrap:wrap;gap:5px}.chips code{background:#fff;border:1px solid var(--rule);padding:.2em .45em}b.heat{color:var(--gold)}
#rates td{white-space:nowrap}#rates tr:last-child td{background:#e1ecff;font-weight:720}
#readout .big{font-size:1.32em}#readout p,#laws p{overflow-wrap:anywhere}
@media(max-width:580px){main{padding:26px 16px 40px}body{font-size:16px}th,td{padding:8px 9px}blockquote{padding:11px 12px}section{margin-left:-6px;margin-right:-6px}nav{gap:6px 12px}h2{margin-top:1.6em}}
@media print{nav,section{display:none}main{padding:0;border:0}body{font-size:10pt}.grid{overflow:visible;border:0}h2,h3{break-after:avoid}tr,blockquote{break-inside:avoid}th{background:#fff;color:#101f35;border-bottom:2pt solid #101f35}a{color:inherit}}
"""
js="""
const el=id=>document.getElementById(id);
const arr=[...new Set(B.map(v=>v.word))];
el('ring').innerHTML=arr.map(v=>'<option>'+v+'</option>').join('');
function rates(){
const rows=B.filter(v=>v.sign===el('dir').value && v.word===el('ring').value);
el('rates').innerHTML='<div class="grid"><table><thead><tr><th>Карта</th><th>Закон</th><th>Д</th><th>С</th><th>J</th><th>Δu/J</th></tr></thead><tbody>'+rows.map(v=>'<tr>'+[v.rule,v.mode==='root'?'κ = '+v.coefficient:v.mode==='linear'?v.coefficient:'Период '+v.b,+v.s_out+ +v.s_in,+v.m_in+ +v.m_out,v.J,v.per_passage||'—'].map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>';
}
const names={E_sufficient:'Свой цвет и прохождение достаточны',distinct:'Действия в двух контекстах различаются',pass_plus:'Задержка вперёд заканчивается',pass_minus:'Задержка назад заканчивается',free_square_ID:'Два свободных такта возвращают цвет'};
el('floors').innerHTML=Object.entries(names).map(([k,v])=>'<label><input type="checkbox" checked id="'+k+'">'+v+'</label>').join('');
function laws(){
 const rows=D.filter(d=>Object.keys(names).every(k=>!el(k).checked||d[k]==='1'));
 el('laws').innerHTML='<p>Осталось <b class="heat">'+rows.length+'</b> из 36</p><div class="chips">'+rows.map(r=>'<code>'+r.solo+' / '+r.contact+'</code>').join('')+'</div>';
}
function hidden(){
 const x=el('one').value,y=el('two').value,d=Math.min(100,Math.max(1,Math.round(+el('size').value||1)));
 const bit=v=>v==='1'?1:0;
 el('readout').innerHTML='<p class="big"><code>1'+x+y+'7B</code> → <b class="heat">'+bit(x)+' '+bit(y)+'</b></p><p>У A₁ и A₂ первые отметки всегда при t = 2 и t = 3. Их цвета в эти моменты равны '+(bit(x)?3:1)+' и '+(bit(y)?2:1)+'.</p><p>При d = '+d+' по прямым временам совпадают все <strong>'+(4n**BigInt(d)).toLocaleString("ru-RU")+'</strong> вариантов. Считывание '+(2*d)+' дополнительных двоичных значений полностью различает их.</p>';
}
for(const k of ['ring','dir'])el(k).onchange=rates;
for(const k of Object.keys(names))el(k).onchange=laws;
for(const k of ['one','two','size'])el(k).oninput=hidden;
rates();laws();hidden();
"""
html='<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Метрономы и правило Власова · 906</title><style>'+css+'</style></head><body><main>'+txt+'</main><script>const B='+json.dumps(get("results/main_blocks.csv"))+',D='+json.dumps(get("results/selection.csv"))+';'+js+'</script></body></html>'
(base/'Metronomes_906.html').write_text(html)
