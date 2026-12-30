"""Generate standalone, offline tabulation without numerical interpolation."""
import json,csv
from pathlib import Path
def rows(file):
    with open('out/'+file+'.csv') as f: return list(csv.DictReader(f))
vals={}
for r in rows('runs'):
    case=r['case']
    if case=='main' and r['q']=='1600' and r['table']=='L':case='med'
    if case in ('main','short') and r['q']!='3200':continue
    if case in ('empty','short_plus','short_dephase','common'):continue
    s=r['word']+('+' if r['sign']=='1' else '−')
    key=(case if r['table']=='L' else case+'R')
    vals.setdefault(key,{}).setdefault(s,{})[r['mask']]=[float(r[k])for k in ['D5','Yp','Li10','Neff','dose','mean_s','Tmin_keV','Tmax_keV','Tstart_keV']]
scores={r['word']+('+'if r['sign']=='1' else '−'):[float(r['chi98']),float(r['sigma_vs_MH'])]for r in rows('observed') if r['table']=='L' and r['mask']=='15'}
body="""<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Четыре подключения · R131</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f5f4ef;color:#192d40;font:16px/1.5 system-ui,sans-serif}main{max-width:960px;margin:auto;padding:22px}h1,h2,h3,p{margin:0 0 .65em}h1{font:600 clamp(31px,5.8vw,57px)/1.05 Georgia,serif;letter-spacing:-.03em}h2{font:600 1.55em/1.2 Georgia,serif}header{padding:12px 0 14px}.tag{font:bold 12px/1.4 ui-monospace,monospace;letter-spacing:1.8px;color:#275c90;margin-bottom:16px}section{margin-bottom:18px;border-radius:12px;padding:21px;background:#fff;border:1px solid #d8dde0}small,.note{font-size:14px;color:#465c70}.note{margin:.65em 0 0}.hero{border:0;background:#122b42;color:white}.hero p{color:#e1ecf7}.ctrl{display:flex;gap:10px;flex-wrap:wrap;margin-bottom:13px}label{font:600 14px system-ui;display:flex;align-items:center;gap:6px}label select{min-width:72px}select{font:inherit;background:white;color:#172d48;border:1px solid #8c9bac;border-radius:6px;padding:.7em;max-width:100%}.ctrl label:last-child{flex:1;min-width:220px;flex-wrap:wrap}.toggle{display:grid;grid-template-columns:repeat(4,1fr);gap:6px}.toggle label{background:#e2edf7;padding:.75em .65em;border-radius:7px;cursor:pointer}.toggle label:has(input:not(:checked)){background:#edeeef;color:#515f6b}input{accent-color:#195187;width:17px;height:17px}.caps{margin:19px 0 10px;display:grid;gap:8px;grid-template-columns:repeat(3,1fr)}.cap{padding:10px 13px;background:#f1f5f8;border-radius:6px}.cap b{font:600 1.46em ui-monospace,monospace;letter-spacing:-.04em;display:block}.cap small{font-size:13px}.stat{font-size:.92em;line-height:1.7}table{border-collapse:collapse;font-variant-numeric:tabular-nums;width:100%;font-size:15px}td,th{padding:.48em .42em;text-align:right;border-bottom:1px solid #e2e6ea}td:first-child,th:first-child{text-align:left}th{font-weight:600;color:#42556b;font-size:13px}tr.sum{background:#f1f5f8;font-weight:bold}tr:last-child td{border:0}.pos{color:#0b5795}.neg{color:#9e420b}.muted{color:#7a828b}.hot{background:#fff1df}.chart{display:grid;grid-template-columns:1fr 1fr;gap:6px}.diagram{font-size:14px;border-top:1px solid #cfd9e2;padding-top:.65em;margin:1em 0}.graphrow{display:grid;grid-template-columns:27px 1fr 70px;gap:10px;align-items:center;font-size:13px;margin:5px 0}.bar{height:12px;border-radius:2px;position:relative;background:linear-gradient(to right,#f0f3f6 49.8%,#708399 49.8%,#708399 50.2%,#f0f3f6 50.2%)}.bar i{position:absolute;height:100%;border-radius:2px}.graphrow span:last-child{text-align:right;font-variant-numeric:tabular-nums}.twocol{display:grid;grid-template-columns:1fr 1fr;gap:15px}summary{cursor:pointer;font-weight:600}details{padding:.7em 0;border-top:1px solid #dae2e8}a{color:#185d95}p:last-child{margin-bottom:0}.eq{padding:10px;background:#f1f5f8;border-left:3px solid #235888;font:16px/1.55 Georgia,serif;margin-bottom:12px}.number{font-variant-numeric:tabular-nums}.flag{color:#92511e;font-weight:700}
@media(max-width:660px){body{font-size:15px}main{padding:11px}section{padding:13px}.twocol{grid-template-columns:1fr}.toggle{grid-template-columns:1fr 1fr}.caps{gap:4px}.cap{padding:7px 4px}.cap b{font-size:clamp(13px,4vw,19px)}.cap small{font-size:11px}td,th{padding:.42em .18em;font-size:clamp(11px,3.34vw,14px)}.ctrl label:last-child{min-width:100%;display:block}.ctrl label:last-child select{display:block;margin-top:6px;width:100%;min-width:0}h2{font-size:1.4em}}@media print{section{break-inside:avoid}main{padding:0}body{background:white}}
</style><main>
<header><div class="tag">СЕРИЯ 906 &nbsp; / &nbsp; R131 &nbsp; / &nbsp; 29.12.2026</div><h1>Арриги и четыре подключения</h1>
<p>Два слова, два направления времени, 16 комбинаций. Измеряем изменения дейтерия, гелия и лития относительно открытого QD.</p></header>
<section class="hero"><h2>Что меняет знак</h2><p>В A+ сумма четырёх отдельных сдвигов D/H положительна, около +6 071 ppm. Взаимодействия дают −9 716 ppm. Вместе получается −3 645 ppm. Самое сильное взаимодействие возникает между механическим отбором и тепловым запасом BH1.</p><p><b>Граница вывода.</b> Цвет управляет чтением прибора по выбранному правилу. Если оставить разрез неподвижным, все цветовые вклады в BBN исчезают. Замена управляемого входа может изменить их знак.</p></section>
<section><h2>Измерительный прибор</h2>
<div class="ctrl"><label>Ветка <select id="branch"><option>A+</option><option>A−</option><option>B+</option><option>B−</option></select></label><label>Вариант <select id="scenario">
<option value="main">Разрез QD · LINX</option><option value="mainR">Разрез QD · PRIMAT</option><option value="passive">Неподвижный разрез</option><option value="support">Переключение опоры</option><option value="other">Противоположный сосед</option><option value="dephase">Без когерентности</option><option value="plus">Контакт W₊ вместо W₋</option><option value="early">Окно 0…7</option><option value="revdrive">Обратный порядок ударов в −</option><option value="first">Старт с первого выпуска</option><option value="equal">Фиксированный бюджет слова</option><option value="fast">Период 0,5 с</option><option value="slow">Период 2 с</option><option value="half">Амплитуда F = 0,5</option><option value="short">Отдельное кольцо из 4 букв</option><option value="shortR">4 буквы · PRIMAT</option>
</select></label></div>
<div class="toggle"><label><input type="checkbox" checked>V · Власов</label><label><input type="checkbox" checked>Q · Кутриты</label><label><input type="checkbox" checked>M · Метрономы</label><label><input type="checkbox" checked>H · BH1</label></div>
<div id="nums" aria-live="polite"></div>
<p class="note">Верхнее число даёт выход сети. Ниже показано 10⁶ ln(X/X<sub>QD</sub>) в ppm. Литий включает будущий распад ⁷Be. ω<sub>b</sub> = 0,02230. В основном опыте F = 1, λ = 1 с за период. Шкалы выбраны для сравнения.</p>
<div id="bars"></div><div id="component"></div>
<p class="note">Вклад Шепли усреднён по порядкам включения выбранных модулей. В таблице ниже те же изменения разделены на чистые члены. Складывать две таблицы между собой нельзя.</p></section>
<section><h2>Отдельные вклады и взаимодействия</h2><div id="terms"></div><p class="note">Каждый смешанный член — конечная разность с вычитанием всех эффектов меньших подмножеств. При снятии галочки остаются только члены включённых модулей.</p></section>
<section><h2>Вперёд и назад</h2><div id="dir"></div><p class="note">Сдвиги относительно QD в ppm для выбранных модулей. Оба запуска начинаются с одного слова. Обращён шаг кольца, у открытого детектора снова вакуум снаружи. Механика и BBN идут по положительному времени.</p></section>
<section><h2>Фаза и окружение</h2><p>На полном кольце A, разрез 21, после шести прямых шагов вероятность перестройки с участием отмеченной четвёрки равна 23/128 для W₊, 83/128 для W₋ и 53/128 без когерентности. На B, разрез 0, после восьми шагов получены 5/8, 1/8 и 3/16.</p>
<p>В основном окне замена W₊ на W₋ меняет 17 из 192 вероятностей A+ и 12 из 192 для B+. На обеих обратных ветках эти фазы дают одинаковые показания. Декогеренция всё же меняет одну пробу A−.</p>
<h3>Чистая смена фазы в BBN</h3><p class="note">Здесь и далее приведены фиксированные сравнения, независимо от переключателей прибора. Все модули включены, LINX. Значения равны 10⁶ ln(X₋/X₊) для двух контактных операторов.</p><div id="phase"></div>
<p class="note">На отдельном кольце из четырёх букв действие Q и VQ комплексно сопряжено. Для действительной подготовки и диагонального чтения вероятности совпадают. На полном кольце Власов действует также на окружающие 20 носителей.</p></section>
<section><h2>Проверка способа подключения</h2><p>Сравниваем VQMH с MH. Числа показывают изменение D/H в ppm при добавлении обоих цветовых механизмов.</p><div id="sensitivity"></div>
<p class="note">В первом варианте геометрический сигнал переключает разрез для подсчёта квантов, во втором переключает четырёхбуквенный вход опоры. В пассивной схеме переключения нет. Знак цветового отклика зависит от того, чем управляет сигнал.</p></section>
<section><h2>Сопоставление с наблюдениями</h2><p>Полная сборка, основной вариант LINX, при F = λ = 1 и ω<sub>b</sub> = 0,02230. Последняя колонка даёт расстояние между VQMH и MH с учётом ковариации. Это расстояние между расчётами в единицах совместной ошибки.</p><div id="obs"></div>
<p>После варьирования ω<sub>b</sub> и F ≥ 0 при λ = 1 с минимум полной модели лежит у F = 0. Для LINX χ² ≈ 3,630 и для PRIMAT ≈ 3,506. Наблюдения не выделяют четыре вклада раздельно.</p><p class="note">Использованы D/H по <a href="https://arxiv.org/abs/2601.22239">LBT V</a>, Yₚ по <a href="https://arxiv.org/abs/2601.22238">LBT IV</a>, звёздный литий по <a href="https://pdg.lbl.gov/2026/reviews/rpp2026-rev-bbang-nucleosynthesis.pdf">PDG</a> как нижнее ограничение и <a href="https://doi.org/10.1103/PhysRevD.110.103551">ковариация Planck + BAO</a>. Для D+D принято ρ = 0,98 как сценарий. Два набора скоростей работают на общем интеграторе.</p></section>
<section><h2>Как устроен расчёт</h2>
<details open><summary>Проба и переключение</summary><p>На полном именованном кольце из 24 носителей Власов меняет контактный обмен S на цикл C. На четырёх исходных носителях мотива опоры кутритная поправка равна W₋C⁻¹. Флаг фиксирует хотя бы одно слияние или деление с их участием. Пробы взяты на независимых копиях после j = 1…8 тактов, до действия I следующего шага.</p><div class="eq">pᵢ = ⟨|Pᵢ − Pᵢ(S)|⟩, &nbsp; Ēᵢ = (1 − pᵢ) Eᵢ + pᵢ Eᵢ₊ₛ.</div><p>Контроль S детерминирован, s = ±1, индексы циклические. Переключение на один соседний разрез введено для эксперимента. Расчёт усредняет источник до BBN. При M единица выпуска Eᵢ/4608 допускается лишь при зарегистрированной потере тика. Без M используется один импульс в 177,5666 периода.</p></details>
<details><summary>Донор BH1 и шкала времени</summary><p>Старт по первому возможному подтверждению срыва среди 128 подготовок, 74,27425 периода. Плазма определяет температуру из возраста. Моментам выпуска полной модели соответствуют 63,90…121,01 кэВ на базовой шкале. Энергию до выпуска храним в компоненте с плотностью ∝ a⁻³, после — ∝ a⁻⁴. В предыстории учтены излучение и вакуумный член. Непрерывность полной плотности проверена в каждом событии.</p><p>Смена H также меняет предысторию и нормировку энергии. Выбранная модель донора взята из ветки Thermo. Микроскопическая связь цветового кольца с тепловым сектором остаётся гипотезой.</p></details>
<details><summary>Точность и пределы</summary><p>Выполнены 480 обращений полных цветных колец и 160 обращений малых. Проверены 48 опорных строк Standard. Смена двух самых подробных сеток сдвигает члены разложения менее чем на 0,003 ppm. Это оценка устойчивости вычислений к сетке. Систематика физического подключения значительно больше.</p><p>Уровень вероятностей относится к конечному окну. Термодинамика трения не обращалась. В основе расчёта 12 ядерных реакций, 8 нуклидов и фиксированные слабые скорости. Восстановление исходного слова по BBN не предполагается.</p></details></section>
<footer class="tag">R131 &nbsp; / &nbsp; ЧЕТЫРЕ ПОДКЛЮЧЕНИЯ &nbsp; / &nbsp; СЕРИЯ 906</footer></main>
"""
script="""
<script>
const bank=@@BANK@@,stats=@@SCORES@@, ids='VQMH', symbols=['A+','A−','B+','B−'], by=id=>document.getElementById(id);
const fmt=(n,k=2)=>n.toLocaleString('ru-RU',{minimumFractionDigits:k,maximumFractionDigits:k,useGrouping:false});
function td(n,k=2){const x=Math.abs(n)<.5*10**(-k)?0:n;return '<td class="'+(x>0?'pos':(x<0?'neg':'muted'))+'">'+(x>0?'+':'')+fmt(x,k).replace('-','−')+'</td>'}
function tab(id,arr,head=['Член','D/H','Yₚ','Li/H'],sum=false){
 by(id).innerHTML='<table><thead><tr>'+head.map(h=>'<th>'+h+'</th>').join('')+'</tr></thead><tbody>'+arr.map(([l,...v],i)=>'<tr class="'+(sum&&i===arr.length-1?'sum':l==='MH'?'hot':'')+'"><td>'+l+'</td>'+v.map(x=>typeof x==='string'?'<td>'+x+'</td>':td(x)).join('')+'</tr>').join('')+'</tbody></table>'
}
function diff(a,b){return a.slice(0,3).map((n,i)=>1e6*Math.log(n/b[i]))}
function tag(m){return [...ids].filter((c,j)=>(m>>j)&1).join('')||'QD'}
const checks=[...document.querySelectorAll('input')];
function render(){
 let m=checks.reduce((z,x,i)=>z+(x.checked?1<<i:0),0),s=by('branch').value,k=by('scenario').value,r=bank[k][s],p=r[m],v=diff(p,r[0]);
 let format=['D/H × 10⁵','Yₚ','Li/H × 10¹⁰'];
 let panel=format.map((x,i)=>'<div class="cap"><small>'+x+'</small><b>'+fmt(p[i],i===1?6:5)+'</b><small>'+(v[i]>0?'+':'')+fmt(v[i],1)+' ppm</small></div>').join('');
 by('nums').innerHTML='<div class="caps">'+panel+'</div><div class="stat"><b>'+s+' · '+tag(m)+'</b> &nbsp; N<sub>eff</sub> = '+fmt(p[3],5)+' &nbsp; Сумма весов '+fmt(p[4],6)+'<br>Средний возраст '+fmt(p[5])+' с &nbsp; Выпуск '+fmt(p[6])+(p[7]!==p[6]?'…'+fmt(p[7]):'')+' кэВ'+(p[8]?' &nbsp; Старт BH1 при '+fmt(p[8])+' кэВ':'')+'</div>';
 let vec=Array.from({length:16},(_,j)=>diff(r[j],r[0]));
 for(let b of [1,2,4,8])for(let j=1;j<16;j++)if(j&b)vec[j]=vec[j].map((x,i)=>x-vec[j^b][i]);
 let use=Array.from({length:15},(_,j)=>j+1).filter(j=>(j&m)===j).sort((a,b)=>tag(a).length-tag(b).length||a-b),terms=use.map(j=>[tag(j),...vec[j]]),parts=[];
 for(let j=0;j<4;j++)if(m>>j&1)parts.push([ids[j],...[0,1,2].map(i=>use.reduce((z,b)=>z+((b>>j)&1?vec[b][i]/tag(b).length:0),0))]);
 let scale=Math.max(.0001,...parts.map(x=>Math.abs(x[1])));
 by('bars').innerHTML=m?'<div class="diagram"><b>Шепли · D/H</b> &nbsp; <small>ppm · ноль по центру</small>'+parts.map(([l,n])=>'<div class="graphrow"><b>'+l+'</b><div class="bar"><i style="width:'+Math.abs(n)/scale*50+'%;'+(n<0?'right:50%;background:#bc602d':'left:50%;background:#327ab5')+'"></i></div><span>'+(n>0?'+':'')+fmt(n,1)+'</span></div>').join('')+'</div>':'<p>Открытый QD без добавок.</p>';
 tab('component',[...parts,['Итого',...v]],['Шепли','D/H','Yₚ','Li/H'],true);
 tab('terms',[...terms,['Итого',...v]],undefined,true);
 tab('dir',symbols.map(a=>[a,...diff(bank[k][a][m],bank[k][a][0])]),['Ветка','D/H','Yₚ','Li/H']);
}
tab('phase',symbols.map(s=>[s,...diff(bank.med[s][15],bank.plus[s][15])]),['Ветка','D/H','Yₚ','Li/H']);
tab('sensitivity',symbols.map(s=>[s,...['med','support','passive'].map(k=>diff(bank[k][s][15],bank[k][s][12])[0])]),['Ветка','Разрез','Опора','Пассивно']);
tab('obs',symbols.map(s=>[s,fmt(stats[s][0],3),fmt(stats[s][1],5)]),['Ветка','χ²','Расстояние']);
document.querySelectorAll('select,input').forEach(el=>el.addEventListener('change',render));render();
</script></html>"""
Path('Four_906.html').write_text(body+script.replace('@@BANK@@',json.dumps(vals,separators=(',',':'))).replace('@@SCORES@@',json.dumps(scores)))
