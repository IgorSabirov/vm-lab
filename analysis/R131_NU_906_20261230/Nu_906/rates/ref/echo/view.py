"""Generate the offline report at the root of this experiment."""
from pathlib import Path
import csv,json
def read(n):
    with open('results/'+n+'.csv')as f:return list(csv.DictReader(f))
def key(r):return r['word']+('+'if r['sign']=='1'else '−')
def take(r,s):return [float(r[k])if r[k]else None for k in s.split()]
panel={};fit={};stage={};test={}
for r in read('fscan_pairs'):
    if r['q']=='3200'and r['scale']=='log':
        k=('A+' if r['sign']=='1'else 'A−')+r['table']+r['channel']+r['pair']
        panel.setdefault(k,[]).append(take(r,'F single1 single2 interaction ratio1 ratio2'))
for r in read('fit_pairs'):
    if r['q']=='3200':
        fit.setdefault(key(r)+r['table'],[]).append(take(r,'d_joint MH_chi2 VQMH_chi2 delta_chi2 MH_w VQMH_w d_BBN d_BBN3_symmetric ppm_D ppm_Y ppm_Li'))
for r in read('bridge_stage'):
    stage[key(r)+r['case']]=[int(r[t])for t in ['trials','changed_trials','changed_cuts','changed_times']]
for r in read('bridge_delta'):
    if r['q']=='3200':test[key(r)+r['table']+r['case']]=take(r,'D Y Li d_joint')
assert len(panel)==72 and len(fit)==8 and all(len(t)==10 for t in panel.values())
raw=json.dumps([panel,fit,stage,test],separators=(',',':'),ensure_ascii=False)
html="""<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>906 · Эхо и отклик BBN</title><style>
:root{--txt:#172b40;--a:#14578a;--o:#a04914;--line:#d4dfe4;--tint:#edf4f7}
*{box-sizing:border-box}body{margin:0;background:#f4f3ee;color:var(--txt);font:16px/1.53 system-ui,sans-serif;font-variant-numeric:tabular-nums}main{margin:auto;max-width:950px;padding:24px}section{background:white;border:1px solid #d8dee1;padding:23px 26px;border-radius:14px;margin:17px 0}header{padding:12px 0}h1,h2{font:600 30px/1.15 Georgia,serif;margin:0 0 .48em}h1{font-size:clamp(38px,5vw,60px);letter-spacing:-.03em}h3{font-size:1em;margin:1.25em 0 .45em}p{margin:.45em 0 .7em}p:last-child{margin-bottom:0}.meta{font:700 12px/1.5 ui-monospace,monospace;letter-spacing:1.7px;color:var(--a);margin-bottom:14px}.tip,small{color:#475e71;font-size:14px}.nav{display:flex;flex-wrap:wrap;gap:5px 18px}.nav a{font-weight:600;text-decoration:none}a{color:#185883}.controls{display:flex;gap:8px;flex-wrap:wrap;align-items:center;margin:14px 0}label{font-size:14px;font-weight:600;display:flex;gap:6px;align-items:center}select{font:inherit;color:#15344e;background:#fff;border:1px solid #8ca3b3;border-radius:6px;padding:.6em .5em;max-width:100%}.card{padding:16px;border-radius:10px;background:var(--tint);margin:13px 0}.hero{background:#112c45;border:0;color:#fff}.hero .meta{color:#a0d9ee}code{font-size:.94em;color:#174976}table{border-collapse:collapse;width:100%;font-size:15px}td,th{padding:.48em .43em;border-bottom:1px solid var(--line);text-align:right}td:first-child,th:first-child{text-align:left}th{color:#425c72;font-weight:600;font-size:.92em}tr:last-child td{border:0}tbody tr.focus{background:#ffeedb}tbody tr:nth-child(even):not(.focus){background:#f6f8fa}.hi{color:var(--a)}.lo{color:var(--o)}.zero{color:#5d7183}.eq{font:19px/1.5 Georgia,serif}.range{display:flex;gap:12px;align-items:center}.range input{min-width:0;flex:1;accent-color:#21669a}.range output{font-weight:600;min-width:48px}button{cursor:pointer;border:1px solid var(--line);font:inherit;border-radius:6px;background:white;color:var(--a);padding:.3em .7em}.row{display:grid;grid-template-columns:36px 1fr 65px;gap:9px;align-items:center;margin:5px 0}.track{height:14px;background:#fff;border-radius:3px;overflow:hidden}.track div{height:100%;width:0;background:#246297}.row b:last-child{text-align:right}.row.last .track div{background:#b35c23}.legend{font-size:13px;display:flex;gap:20px;flex-wrap:wrap}.legend .hi{font-weight:bold}.wide{overflow-x:auto}details{border-top:1px solid var(--line);margin-top:12px;padding-top:8px}summary{font-weight:600;cursor:pointer}svg{width:100%;display:block;max-height:215px}footer{padding:12px 5px}
@media(max-width:605px){body{font-size:15px}main{padding:11px}h2{font-size:25px}section{padding:15px 12px}td,th{font-size:clamp(10px,3.1vw,14px);padding:.55em .23em}label{font-size:13px}.controls{gap:7px}.card{padding:11px}.tip{font-size:13px}.wide table{min-width:376px}.controls label.stretch{display:block;width:100%}.stretch select{display:block;width:100%;margin-top:5px}}
@media print{body{background:white}section{break-inside:avoid}.nav{display:none}details{display:block}}
</style><main>
<header><div class="meta">R131 &nbsp; / &nbsp; 906 &nbsp; / &nbsp; 30.12.2026</div><h1>Эхо и отклик BBN</h1>
<p>Проверка сопряжения на кольцах из 4 и 24 носителей, масштабирования по амплитуде и различимости по измерениям.</p>
<nav class="nav"><a href="#prep">Подготовка</a><a href="#echo">Эхо</a><a href="#rate">Амплитуда</a><a href="#fit">Подгонка</a><a href="#read">Каналы BBN</a></nav></header>
<section class="hero"><div class="meta">ОСНОВНОЙ РЕЗУЛЬТАТ</div><h2>Две разные причины нуля</h2><p>В B− сопряжение подготовки меняет геометрию в 11 пробах. Переключение разреза не меняет ни одной порции энергии. При совместной оценке плотности и амплитуды обе модели достигают минимума при F = 0. Здесь уже исчезает сам источник.</p></section>
<section id="prep"><div class="meta">A &nbsp; / &nbsp; ТОЧНОЕ РЕШЕНИЕ</div><h2>Поменять знак фазы</h2>
<p>Мотив <code>2111</code>. Первый носитель приготовлен в состоянии (|2⟩ + eⁱᶿ|3⟩)/√2. Три прямых шага. Считаем вероятность разделения или слияния на следующем шаге.</p>
<div class="card"><div class="range"><label for="theta">θ</label><input id="theta" type="range" min="-180" max="180" step="1" value="90"><output id="deg">90°</output></div>
<div class="controls"><button data-angle="-90">−π/2</button><button data-angle="0">0</button><button data-angle="90">+π/2</button><button data-angle="180">π</button></div>
<div class="row"><b>Q</b><div class="track"><div id="qa"></div></div><b id="qav"></b></div><div class="row last"><b>VQ</b><div class="track"><div id="qb"></div></div><b id="qbv"></b></div>
<div class="eq">P<sub>Q</sub> = (1 + sin θ)/4<br>P<sub>VQ</sub> = (1 − sin θ)/4</div><small>Шкала полос от 0 до 1. Слайдер вычисляет точные формулы, полученные из двух столбцов эволюции.</small></div>
<p>Для вещественного входа сопряжённые законы дают одинаковый ответ. Разность при фазе π/2 ненулевая, когда мнимая часть перекрытия двух столбцов на событии отлична от нуля.</p>
<table><thead><tr><th>Пара цветов</th><th>Вперёд</th><th>Назад</th></tr></thead><tbody><tr><td>1, 2</td><td>12 / 128</td><td>0 / 128</td></tr><tr><td>1, 3</td><td>12 / 128</td><td>0 / 128</td></tr><tr><td>2, 3</td><td>64 / 128</td><td>24 / 128</td></tr></tbody></table>
<p class="tip">Число различий Q и VQ при +π/2. На каждую пару и направление взяты 16 мотивов × 8 моментов. При θ = 0 получено 0 различий из 768.</p></section>
<section id="echo"><div class="meta">B &nbsp; / &nbsp; 28 РАЗБИЕНИЙ</div><h2>Сменить только второй блок</h2>
<p>На четырёх буквах <code>1212</code> два прямых шага первого закона и два второго дают точное расщепление 5/16.</p>
<table><thead><tr><th>Первый блок</th><th>Затем Q</th><th>Затем VQ</th></tr></thead><tbody><tr><td>Q</td><td>133/256</td><td>213/256</td></tr><tr><td>VQ</td><td>213/256</td><td>133/256</td></tr></tbody></table>
<p>Сопряжение всей последовательности сохраняет вероятность. У смешанной последовательности меняется относительная фаза между путями.</p>
<h3>Полное кольцо, A+, разрез 18, j = 2, k = 4</h3>
<p>Удерживаем первый блок Q. Во втором блоке раздельно меняем действие на четырёх отмеченных носителях и на 20 остальных.</p>
<table><thead><tr><th>Окружение</th><th>Исходная фаза</th><th>Сопряжённая</th></tr></thead><tbody><tr><td>Обмен S</td><td>237/256</td><td>237/256</td></tr><tr><td>Цикл C</td><td>53/128</td><td>113/128</td></tr></tbody></table>
<p>Разность разностей равна <b>15/32</b>. Доля изменившихся проб при смене обоих действий равна 480/672 и 56/672 на A±, 507/672 и 54/672 на B±. Это условные результаты конечного окна.</p></section>
<section id="rate"><div class="meta">01 &nbsp; / &nbsp; ВСЕ 16 МАСОК</div><h2>Масштабирование по F</h2>
<p>Плотность ω<sub>b</sub> = 0,02230, период λ = 1 с. У всех шести пар наблюдается линейный член. При F = 0 все эффекты равны нулю, отношения не определены.</p>
<div class="controls"><label>Ветка<select id="sa"><option>A+</option><option>A−</option></select></label><label>Выход<select id="nu"><option value="D">D/H</option><option value="Y">Yₚ</option><option value="Li">Li/H</option></select></label><label>Пара<select id="pair"><option>MH</option><option>VQ</option><option>VM</option><option>VH</option><option>QM</option><option>QH</option></select></label><label>Таблица<select id="tab"><option value="L">LINX</option><option value="R">PRIMAT</option></select></label></div>
<div class="card"><div id="scplot"></div><div class="legend"><span class="hi">● Расчёт</span><span class="lo">— — Если Δ ∝ F² и φ ∝ F</span></div><div class="tip" id="scalehint"></div></div>
<div class="wide" id="fs"></div>
<p class="tip">φ и Δ в 10⁶ ln(X/X₀), ppm. В знаменателях указаны буквы одиночных эффектов. V — Власов, Q — квантовая поправка, M — метрономы, H — тепловой донор BH1. В таблице можно прокручивать столбцы.</p>
<details open><summary>Откуда возникает линейное взаимодействие MH</summary>
<p>Отбор меняет дозу с 608 до 385 единиц. Сначала оставляем прежнее время и заменяем только дозу, затем восстанавливаем полный профиль. Для A+ по дейтерию на LINX при F = 1 эти слагаемые дают −9473,27 и −35,39 ppm. При F → 0 их наклоны равны −9852,66 и −12,70 ppm на единицу F.</p><p>Множитель F применяется после механического условия. Вклад MH лидирует по модулю на всей положительной сетке. Знаки по D, He, Li равны −, −, +.</p></details>
</section>
<section id="fit"><div class="meta">02 &nbsp; / &nbsp; НАБЛЮДЕНИЯ</div><h2>Расстояния и качество подгонки</h2>
<div class="controls"><label>Ветка<select id="fb"><option>A+</option><option>A−</option><option>B+</option><option>B−</option></select></label><label>Таблица<select id="ft"><option value="L">LINX</option><option value="R">PRIMAT</option></select></label></div>
<div id="ftab"></div><p class="tip">Разность χ² берётся в порядке MH минус VQMH. Расстояние d дано в единицах совместной ошибки. Это расстояние между предсказаниями, его нельзя читать как значимость обнаружения.</p>
<div class="controls"><label class="stretch">Подробно <select id="fm"><option value="0">Фиксированы ω и F</option><option value="1" selected>Свободна ω при F = 1</option><option value="2">Свободна ω, F только у VQMH</option><option value="3">Свободны ω и F у обеих</option></select></label></div>
<div class="card" id="fitdetail"></div>
<p>Активны D/H, Yₚ и три координаты Planck+BAO. Для фиксированного расчёта остаётся 5 степеней свободы, при оценке ω — 4. При оценке ω и F номинально 3, на границе F = 0 остаются 4 координаты остатка. Общая граница мешает применять обычную калибровку Δχ².</p>
<p>Звёздный литий влияет на χ² только снизу. На всех табличных решениях штраф равен нулю. Для контрольных отклонений −2, 0 и +2 условных σ штрафы равны 4, 0 и 0.</p></section>
<section id="read"><div class="meta">C &nbsp; / &nbsp; ГЕОМЕТРИЯ → ЭНЕРГИЯ → BBN</div><h2>Что доходит до ядерной сети</h2>
<div class="controls"><label>Ветка<select id="pb"><option>A+</option><option>A−</option><option>B+</option><option>B−</option></select></label><label>Таблица<select id="pt"><option value="L">LINX</option><option value="R">PRIMAT</option></select></label>
<label class="stretch">Опыт<select id="pm"><option value="i">Подготовка с фазой +π/2</option><option value="real">Исходное вещественное состояние</option><option value="echo">Эхо · все длительности</option><option value="same">Эхо · единое чтение Q</option><option value="sym">Эхо · равные длительности</option><option value="22">Эхо · два шага и два шага</option><option value="44">Эхо · четыре шага и четыре шага</option></select></label></div>
<div id="ptable"></div><p id="caption" class="tip"></p><h3>Где различаются истории</h3><div id="stage"></div>
<p class="tip">Сначала число отличающихся проб, затем число разрезов с разным средним переключением, затем число времён с разным весом источника. Амплитуда F = 1.</p>
<details open><summary>Нулевые показания обратной ветки</summary><p>В A− на исходной подготовке устранение когерентности меняет одну вероятность с 0 до 1/2. На разрезе 2 соседний выпуск такой же, два кванта. В B− при сопряжении новой подготовки разницу сохраняют разрезы 11 и 17. Выпуск соседей в каждой паре совпадает, соответственно 2 и 3. До BBN различие исчезает точно.</p>
<p>В дополнительном опыте после обнаружения нулей сдвиг на две позиции назад даёт в B− по дейтерию −113,44 ppm. Это другой прибор, проверяющий причину нуля.</p></details>
</section>
<section><h2>Границы расчёта</h2><p>Ветви + и − начинаются с одной подготовки. Обращается микродинамика. Положительное физическое время используется в механике и BBN. В полной модели кутритное управление действует на четыре из 24 носителей каждого разреза.</p>
<p>Соседний разрез переключается по среднему отклонению флага перестройки от контрольного S. Эта связь с выпуском задана как условие предыдущего опыта. При комплексной подготовке калибровка S остаётся исходной. Условная температура определяется из возраста. Обе ядерные таблицы работают с общим интегратором и фиксированными слабыми скоростями.</p>
<p>Данные <a href="https://arxiv.org/abs/2601.22239">LBT V</a>, <a href="https://arxiv.org/abs/2601.22238">LBT IV</a>, <a href="https://pdg.lbl.gov/2026/reviews/rpp2026-rev-bbang-nucleosynthesis.pdf">PDG</a>, <a href="https://doi.org/10.1103/PhysRevD.110.103551">Planck+BAO</a>. Для D+D ρ = 0,98 взято как сценарий.</p></section>
<footer class="meta">СЕРИЯ 906 &nbsp; / &nbsp; АВТОНОМНЫЙ ОТЧЁТ</footer></main>
"""
script="""
<script>
const [P,F,S,C]=PAYLOAD;
const id=k=>document.getElementById(k), val=k=>id(k).value,put=(k,x)=>id(k).innerHTML=x;
const num=(v,k=2)=>v==null?'—':(Math.abs(v)<.5*10**(-k)?0:v).toFixed(k).replace('.',',').replace('-','−');
function sig(v,k=2){return '<span class="'+(v>0?'hi':v<0?'lo':'zero')+'">'+(v>0&&v>=.5*10**(-k)?'+':'')+num(v,k)+'</span>'}
function table(head,rows,active=-1){return '<table><thead><tr>'+head.map(h=>'<th>'+h+'</th>').join('')+'</tr></thead><tbody>'+rows.map((row,i)=>'<tr class="'+(i===active?'focus':'')+'">'+row.map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('')+'</tbody></table>'}
function phase(){
 let a=+val('theta'),x=Math.sin(a*Math.PI/180);
 put('deg',a+'°');
 [['qa',(1+x)/4],['qb',(1-x)/4]].forEach(([k,v])=>{id(k).style.width=100*v+'%';put(k+'v',num(v,4))})
}
function amplitude(){
 let pair=val('pair'),a=P[val('sa')+val('tab')+val('nu')+pair];
 let fns=['0','1/128','1/64','1/32','1/16','1/8','0,25','0,5','1','2'];
 put('fs',table(['F','φ'+pair[0],'φ'+pair[1],'Δ'+pair,'Δ/φ'+pair[0],'Δ/φ'+pair[1]],a.map(([f,u,v,x,y,z],i)=>[fns[i],num(u,2),num(v,2),sig(x,2),num(y,4),num(z,4)]),8));
 let h=a.slice(1),r=h[7][4],act=h.map(v=>v[4]/r),ref=h.map(v=>v[0]);
 let y0=Math.min(0,...act),y1=Math.max(2,...act),x=i=>38+48*i,y=v=>148-126*(v-y0)/(y1-y0);
 let line=(v,c,d='')=>'<polyline fill="none" stroke="'+c+'" stroke-width="2.6" '+d+' points="'+v.map((u,i)=>x(i)+','+y(u)).join(' ')+'"/>';
 let svg='<svg viewBox="0 0 448 181" role="img" aria-label="Нормированное отношение парного к одиночному по F">';
 for(let v of [0,1,2])svg+='<path stroke="#b9c9d4" d="M38 '+y(v)+' H422"/><text x="18" y="'+(y(v)+5)+'" font-size="13">'+v+'</text>';
 svg+=line(ref,'#a04914','stroke-dasharray="6 5"')+line(act,'#14578a');
 act.forEach((v,i)=>{svg+='<circle cx="'+x(i)+'" cy="'+y(v)+'" fill="#14578a" r="4"/>';if(i%2==0||i===7)svg+='<text text-anchor="middle" x="'+x(i)+'" y="170" fill="#253c52" font-size="13">'+fns[i+1]+'</text>'});
 put('scplot',svg+'</svg>');
 put('scalehint','По вертикали Δ'+pair+'/φ'+pair[0]+' относительно значения при F = 1. По горизонтали F, каждое деление удваивает амплитуду.');
}
function fitview(){
 const T=F[val('fb')+val('ft')],m=+val('fm'),r=T[m],modes=['Исходно','Только ω','F у VQMH','F у обеих'];
 put('ftab',table(['Подгонка','d, σ','χ² MH','χ² VQMH','Δχ²'],T.map((a,i)=>[modes[i],num(a[0],6),num(a[1],4),num(a[2],4),sig(a[3],4)]),m));
 put('fitdetail','<b>ω<sub>b</sub></b> &nbsp; MH '+num(r[4],8)+' &nbsp; VQMH '+num(r[5],8)+'<br>F &nbsp; MH '+(m===3?'0':'1')+' &nbsp; VQMH '+(m>=2?'0':'1')+'<p>d по одним обилиям '+num(r[6],6)+' σ. При формальном двустороннем Li '+num(r[7],6)+' σ.</p>'+table(['ppm','D/H','Yₚ','Li/H'],[['VQMH / MH',...r.slice(8).map(v=>sig(v,2))]])+'<p class="tip">В третьей строке отключение выпуска разрешено только VQMH. Такая разность χ² смешивает влияние цвета и свободу выбора амплитуды.</p>');
}
function transfer(){
 let w=val('pb'),t=val('pt'),k=val('pm'),simple=['i','real'].includes(k);
 let code=simple?['phase','dephase','conj'].map(c=>'C_'+k+'_'+c):['all','phase_S','phase_C','env_Q'].map(c=>k+'_'+c);
 let tags=simple?['W₋ / W₊','Ког. / деког.','ψ / ψ*']:['Эхо / Q','Фаза при S','Фаза при C','Среда при Q'];
 let rows=code.map((l,i)=>{let r=C[w+t+l];return [tags[i],...r.slice(0,3).map(v=>sig(v,3)),num(r[3],6)]});
 if(!simple){let r=C[w+t+k+'_interaction'];rows.push(['Взаимод.',...r.slice(0,3).map(v=>sig(v,3)),'—'])}
 put('ptable',table(['Опыт','D/H','Yₚ','Li/H','d, σ'],rows));
 put('caption',simple?'В млн⁻¹ логарифма отношения. Сопоставлены операторы W₋ и W₊, когерентное и декогерированное движение, подготовка и её сопряжение.':'В млн⁻¹ логарифма отношения. Фаза и среда второго блока меняются по отдельности. Для всех длин усредняем сначала по разбиениям каждой длины, затем по семи длинам от 2 до 8.');
 put('stage',table(['Опыт','Пробы','Разрезы','Времена'],code.map((l,i)=>{let a=S[w+l];return [tags[i],a[1]+' / '+a[0],a[2]+' / 24',a[3]]})));
}
function show(){phase();amplitude();fitview();transfer()}
document.querySelectorAll('button').forEach(b=>b.addEventListener('click',()=>{id('theta').value=b.dataset.angle;phase()}));
document.querySelectorAll('select').forEach(el=>el.addEventListener('change',show));id('theta').addEventListener('input',phase);show();
</script></html>"""
Path('Echo_906.html').write_text(html+script.replace('PAYLOAD',raw))
