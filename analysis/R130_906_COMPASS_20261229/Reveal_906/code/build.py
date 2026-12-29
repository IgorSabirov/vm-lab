"""Offline report. All plotted values are exact fractions from reproduced files."""
from pathlib import Path
from fractions import Fraction as F
import csv,json,subprocess
P=Path(__file__).resolve().parents[1]
def read(file):
    with (P/file).open() as f:return list(csv.DictReader(f))
def md(file):
    return subprocess.check_output(['pandoc','--from=gfm','--id-prefix='+file.replace('/','-')+'-','--to=html5','--wrap=none',str(P/file)],text=True)
laws=['joint','plus','minus']
rays=[r['word'] for r in read('checks/main/tail.csv')]
data={}
for j in read('graph/data/trace.csv'):
    h=int(j['h'])*int(j['sign'])
    data.setdefault(j['law'],{}).setdefault('F',{})[h]=[j['TV_basis'],j['TV_I_dN'],int(j['I_h']),int(j['shared']),j['TV_length']]
for j in read('pairs/data/periodic.csv'):
    data[j['law']].setdefault(j['a'],{})[int(j['t'])]=[j['basis'],j['I'],int(j['t'])]
for j in read('forever/results/trace.csv'):
    data[j['law']].setdefault('infinite',{})[int(j['t'])]=[j['TV_basis'],j['TV_I'] or '—',int(j['t'])]
for law in laws:
    assert len(data[law]['F'])==26 and len(data[law]['18'])==16 and len(data[law]['90C'])==10 and len(data[law]['infinite'])==41
    assert all(F(row[0])==0 for t,row in data[law]['infinite'].items()if t<=0)
s="""<!DOCTYPE html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>906 · Проявление различия и стрела времени</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f7f7f2;color:#172e40;font:17px/1.6 system-ui,sans-serif}main{max-width:880px;margin:auto;padding:28px 24px 68px}header,footer{border-top:3px solid #14566a;color:#184658;padding:14px 0;font-size:13px;letter-spacing:.075em}h1,h2,h3{line-height:1.2;text-wrap:balance}h1{font:normal clamp(37px,6vw,57px)/1.08 Georgia,serif;letter-spacing:-.035em;margin:18px 0 26px}h2{font-size:1.42em;border-top:1px solid #b3c5c3;margin:40px 0 14px;padding-top:25px}h3{font-size:1.23em}h1+p{font-size:1.12em}strong,summary{color:#075969}li{margin:.55em 0}ul,ol{padding-left:1.3em}code{font: .97em ui-monospace,monospace;overflow-wrap:anywhere}blockquote{margin:1.35em 0;padding:.05em 1em;border-left:4px solid #007468;background:#e2f0eb;font-weight:600}pre{white-space:pre-wrap}.roll{overflow:auto;margin:1.35em 0;background:#fff;border:1px solid #cedddd;border-radius:10px}table{border-collapse:collapse;width:100%;font-size:15px;line-height:1.4;font-variant-numeric:tabular-nums}th,td{padding:.72em;text-align:left}th{background:#183c52;color:white}tr:nth-child(even){background:#f0f4f5}details{border-top:1px solid #bbcdcd;padding:16px 0;overflow-wrap:anywhere}summary{cursor:pointer;font-weight:670;line-height:1.35}details h1{font-size:1.65em}footer{margin-top:24px;border-width:1px;letter-spacing:normal}.box{padding:19px;margin:24px 0;background:#e5efee;color:#173847;border:1px solid #abc6c5;border-radius:15px;font-size:15px}button,select{font:inherit;color:#113d54;background:#fff;border:1px solid #9ab6be;border-radius:7px;min-height:42px;padding:5px 10px;max-width:100%;cursor:pointer}button{min-width:42px}.row{display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;margin:10px 0}.box input{flex:1;min-width:60px;min-height:37px;accent-color:#155877}.box h3{margin:0 0 12px}.box p{margin:8px 0 0}.box .stats{display:grid;gap:8px;grid-template-columns:1fr 1fr}.stat{padding:10px 12px;background:#fff;border-radius:8px;line-height:1.35}.stat b{display:block;font-size:24px;font-weight:640;color:#075969}.caption{font-size:13px;color:#365568}.ringline{word-break:break-all;letter-spacing:.12em;padding:9px 12px;background:#fff;font:17px/1.5 monospace;border-radius:8px}.ringline b{background:#204b65;color:white;border-radius:4px;padding:0 2px}.pulse{height:72px;display:flex;align-items:stretch;gap:3px;border-bottom:1px solid #7695a5;margin-top:13px}.bar{background:#d0e2e2;flex:1;display:flex;align-items:end}.bar i{display:block;width:100%;background:#08736b}.bar.sel{outline:2px solid #1d344e;outline-offset:0;background:#fff}.bar.sel i{background:#174557}.axis{display:flex;justify-content:space-between;font-size:12px;margin:4px 0}nav a{display:inline-block;padding:4px 10px 4px 0;color:#0a6074;font-size:14px}
@media(max-width:560px){main{padding:20px 14px 48px}body{font-size:16px}header{font-size:11px}table{font-size:13px}th,td{padding:8px 6px}.box{padding:12px 10px;font-size:14px}.box button{padding:5px 9px}h2{font-size:1.32em}.pulse{gap:2px}.stat{font-size:13px;padding:9px}.stat b{font-size:21px}}
@media print{body{background:#fff;font-size:11pt}main{max-width:none;padding:0}.box,nav,details{display:none}th{background:#fff;color:#000}.roll{overflow:visible;break-inside:avoid}table{font-size:10pt}h2,h3{break-after:avoid}}
</style>
<main><header>СЕРИЯ 906 &nbsp; / &nbsp; АРРИГИ И ВЛАСОВ &nbsp; / &nbsp; 29.12.2026</header>"""
ray="""<section class="box" id="ray" hidden><h3>Однозначная траектория из 84</h3>
<div class="row"><strong id="rt"></strong><span id="rn"></span></div>
<div class="ringline" id="rw"></div><div class="row"><button id="rm" aria-label="На шаг ближе к началу">−</button><input type="range" id="rs" min="0" max="420" value="0" aria-label="Обратных шагов"><button id="rp" aria-label="Ещё обратный шаг">+</button></div>
<div class="row"><button id="r0">Старт</button><button id="r1">После 6 шагов</button><button id="r2">После 420</button></div>
<p class="caption">Каждая цифра — маска вершины. Выделены два носителя. На всех показанных шагах срез перед обратным цветовым оператором не содержит их встречи.</p></section>"""
interf="""<section class="box" id="plot" hidden><h3>В какой момент различие действует</h3>
<div class="row"><select id="case" aria-label="Опыт"><option value="F">Фаза из одного входа F</option><option value="infinite">Одна пара на двух полуосях</option><option value="18">Цикл 18 и 1A</option><option value="90">Цикл 90 и D0</option><option value="90C">90C и D0C назад</option></select>
<select id="law" aria-label="Закон"><option>joint</option><option>plus</option><option>minus</option></select></div>
<p class="caption" id="hint"></p>
<div class="row"><strong id="tick"></strong><span>Расстояние TV от 0 до 1</span></div>
<div class="pulse" id="bars"></div><div class="axis" id="axis"></div><div class="row"><button id="minus" aria-label="Предыдущий срез">−</button><input type="range" min="0" max="25" id="ts" value="21" aria-label="Срез"><button id="plus" aria-label="Следующий срез">+</button></div>
<div class="stats"><div class="stat">Все конфигурации<b id="tv"></b></div><div class="stat"><span id="it"></span><b id="iv"></b></div></div><p id="msg" class="caption" aria-live="polite"></p>
<div class="row"><button id="earlier">К началу шкалы</button><button id="target">К примеру</button></div></section>"""
body=md('REPORT.md')
assert all('<!--'+x+'-->'in body for x in ['RAY','INTERF','CYCLE'])
body=body.replace('<!--RAY-->',ray).replace('<!--INTERF-->',interf).replace('<!--CYCLE-->','<nav><a href="#plot">Сравнить примеры на шкале времени ↑</a></nav>')
for title,path in [('Доказательство ориентации и всех 45 исключений','PROOF.md'),('Отбор начальной конфигурации без меток и опыт с фазой','graph/README.md'),('Доказательство на неограниченном времени','forever/PROOF.md'),('Проверки циклов и всех пар','pairs/README.md'),('Файлы, команды и ограничения проверки','README.md')]:
    body+='<details><summary>'+title+'</summary>'+md(path)+'</details>'
s+=body.replace('<table','<div class="roll"><table').replace('</table>','</table></div>')
s+='<footer>Reveal_906 · Воспроизводимый расчёт и исходные данные в Reveal_906.zip</footer></main><script>const D='+json.dumps(data,separators=(',',':'))+',R='+json.dumps(rays,separators=(',',':'))
s+="""
const g=id=>document.getElementById(id), set=(k,v)=>g(k).textContent=v, label=t=>t<0?'−'+(-t):t>0?'+'+t:'0'
function val(x){let [a,b=1]=x.split('/');return a/b}
function rayView(){let j=+g('rs').value,a=R[j];set('rt','Шаг '+label(-j));set('rn','Вершин — '+a.length);g('rw').innerHTML=a.replace(/[1-9A-F]/g,'<b>$&</b>')}
const example={F:9,'18':3,'90':-3,'90C':-5,infinite:1}
function items(){return D[g('law').value][g('case').value]}
function keys(){return Object.keys(items()).map(Number).sort((a,b)=>a-b)}
function render(){
 const S=items(),M=g('case').value,T=keys(),j=+g('ts').value,t=T[j],v=S[t]
 set('tick','Срез '+label(t));set('tv',v[0]);set('it','Перестройка I · '+label(v[2]));set('iv',v[1])
 set('hint',M==='F'?'Сравнение с контролем без перекрёстных членов. На шкале показаны все веса конфигураций в совокупности. Нулевой срез пропущен.':'На шкале показано расстояние между полными распределениями для двух входов. Высота 1 означает полное разделение.')
 g('bars').innerHTML=T.map((k,i)=>'<div class="bar '+(j===i?'sel':'')+'" title="'+label(k)+' · '+S[k][0]+'"><i style="height:'+(100*val(S[k][0]))+'%"></i></div>').join('')
 g('axis').innerHTML='<span>'+label(T[0])+'</span><span>'+label(T[T.length-1])+'</span>'
 set('msg',M==='F'?'Общих конфигураций у частей — '+v[3]+'. По длине TV = '+v[4]+'. Вперёд проверяется следующее I, назад — только что выполненное.':(t===0?'Исходная подготовка. Переход ещё не выполнен.':'Второе число относится к именованным действиям на переходе к этому срезу.')+' Значения приведены без округления.')
}
function step(id,j,f){let r=g(id);r.value=Math.max(+r.min,Math.min(+r.max,j));f()}
function change(){let k=keys();g('ts').max=k.length-1;step('ts',k.indexOf(example[g('case').value]),render)}
g('case').onchange=change;g('law').onchange=render;g('ts').oninput=render
g('minus').onclick=()=>step('ts',+g('ts').value-1,render);g('plus').onclick=()=>step('ts',+g('ts').value+1,render)
g('earlier').onclick=()=>step('ts',0,render);g('target').onclick=change;g('rs').oninput=rayView
g('rm').onclick=()=>step('rs',+g('rs').value-1,rayView);g('rp').onclick=()=>step('rs',+g('rs').value+1,rayView)
;[0,6,420].forEach((j,i)=>g('r'+i).onclick=()=>step('rs',j,rayView))
change();rayView();g('plot').hidden=false;g('ray').hidden=false
</script></html>
"""
(P/'Reveal_906.html').write_text(s,encoding='utf8')
