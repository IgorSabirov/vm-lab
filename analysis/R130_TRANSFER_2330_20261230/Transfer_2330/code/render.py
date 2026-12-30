from pathlib import Path
import subprocess,csv,json,re
R=Path(__file__).resolve().parents[1]
data={}
for key,label in [('odd','233 с 101 нулём'),('even','233 со 100 нулями'),('2330','2330'),('23300000000000','233 с 11 нулями'),('906','906'),('3000000300000000','Две тройки, расстояния 7 и 9'),('length100','Две тройки, расстояния 9 и 91')]:
    series=[label]
    for way in ['forward','reverse']:
        with (R/'runs/direct'/f'{key}_{way}.csv').open()as f:
            series.append([[int(r['t']),int(r['u'])]for r in csv.DictReader(f)])
    data[key]=series
doc=subprocess.check_output(['pandoc','-f','markdown+tex_math_dollars','-t','html5','--mathml',str(R/'REPORT.md')]).decode()
doc=re.sub('<colgroup>.*?</colgroup>','',doc,flags=re.S)
doc=doc.replace('<table','<div class="scroll"><table').replace('</table>','</table></div>')
doc=re.sub('(<math display="block".*?</math>)',r'<div class="eq">\1</div>',doc,flags=re.S)
n=iter(range(1,20))
doc=re.sub('<h2[^>]*>',lambda m:f'<h2 id="s{next(n)}">',doc)
head="""<!doctype html><html lang=ru><meta charset=utf-8><meta name=viewport content="width=device-width,initial-scale=1"><title>Арриги — Власов · Чётность зазора</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f8f7f3;color:#152943;font:17px/1.58 system-ui,sans-serif}main{max-width:900px;padding:0 25px 80px;margin:auto}header{font:700 12px/1.7 ui-monospace,monospace;letter-spacing:1.3px;display:flex;justify-content:space-between;gap:12px;flex-wrap:wrap;padding:24px 0 16px;border-bottom:2px solid #152943;color:#244d87}h1{font:600 clamp(34px,5.4vw,55px)/1.09 Georgia,serif;letter-spacing:-.03em;margin:26px 0 20px;max-width:850px}h1+p{font-size:1.13em}h2{border-top:1px solid #546477;margin:46px 0 14px;padding-top:22px;line-height:1.15;font-size:28px}h3{margin:32px 0 10px;font-size:21px}p{max-width:82ch;overflow-wrap:anywhere}a{color:#164da4;text-underline-offset:4px}nav{display:flex;gap:5px 17px;flex-wrap:wrap;margin-top:17px;font-weight:600;font-size:14px}.scroll,.eq{overflow-x:auto;margin:20px 0 22px;border:1px solid #d7dce0;background:white;border-radius:10px}.eq{padding:19px 14px}math[display=block]{width:max-content;margin:0 auto;font-size:1.1em}math{font-family:math,serif}table{width:100%;border-spacing:0;font-size:15px;line-height:1.38;font-variant-numeric:tabular-nums}td,th{text-align:left;padding:12px;white-space:nowrap}th{color:#fff;background:#1a365c}tbody tr:nth-child(even){background:#f0f4fa}tbody tr+tr td{border-top:1px solid #e4e7ec}code{font:0.92em ui-monospace,monospace;color:#164280}strong{color:#0f386c}
figure{padding:21px 23px;margin:25px 0;border-radius:15px;background:white;box-shadow:0px 5px 24px #172c4310;border:1px solid #d5dce3}figcaption{font-weight:700;line-height:1.24;font-size:21px;margin-bottom:16px}label{font-weight:600;font-size:14px}select{display:block;font:inherit;max-width:100%;width:100%;margin:5px 0 8px;padding:10px 12px;border:1px solid #abc;border-radius:6px;color:#162d51;background:white}svg{display:block;width:100%;margin:3px auto}svg text{font:16px system-ui;fill:#354966}.nums{border-top:1px solid #d0dbe6;display:flex;gap:1rem;justify-content:space-between;flex-wrap:wrap;padding-top:12px;font-size:15px;line-height:1.4;font-variant-numeric:tabular-nums}.nums b{display:block;font-size:23px}#u1{color:#154ca9}#u2{color:#a54409}input{width:100%;accent-color:#183963}small{display:block;font-size:14px;color:#495974;line-height:1.45;margin-top:10px}.eq+p{margin-top:8px}#s1{margin-top:28px}
@media(max-width:600px){main{padding:0 15px 42px}body{font-size:16px}header{font-size:10px;gap:3px;padding:15px 0 12px}td,th{font-size:13px;padding:10px 8px}h2{font-size:23px}h1+p{font-size:17px}figure{padding:15px 12px}figcaption{font-size:18px}.nums{font-size:13px;gap:5px}.nums b{font-size:18px}.eq{padding:13px 8px}math[display=block]{font-size:1em}}@media print{body{background:#fff;font-size:11pt}main{max-width:100%}nav,input,select,label{display:none}h2,h3{break-after:avoid}.eq,.scroll,figure{break-inside:avoid;box-shadow:none}td,th{font-size:9pt}th{background:#ddd;color:#102238}}
</style><main><header><span>СЕРИЯ 906 &nbsp; / &nbsp; ГИБРИД G</span><span>30.12.2026</span></header>
<nav><a href="#trajectories">Траектории</a><a href="#s2">Прогноз</a><a href="#s3">Счётчики</a><a href="#s4">Доказательство</a><a href="#s6">Контрпример</a><a href="#s7">Другие числа</a></nav>"""
plot="""<figure id="plot" hidden>
<figcaption>Рост в обе стороны от одного старта</figcaption>
<label>Начальное кольцо<select id="word">"""+''.join(f'<option value="{k}">{v[0]}</option>' for k,v in data.items())+"""</select></label>
<svg id="chart" viewBox="0 0 550 282" role="img" aria-label="Квадрат длины кольца по времени, сплошная линия вперёд и пунктир назад"></svg>
<label>Прошедшие такты<input type=range value=1048576 min=0 max=1048576 step=1 id="time"></label>
<div class="nums"><span>Время |t|<b id="age"></b></span><span>Вперёд, u(+t)<b id="u1"></b></span><span>Назад, u(−t)<b id="u2"></b></span></div>
<small>По вертикали дан квадрат числа вершин в миллионах. Сплошная линия показывает прямой ход, пунктир — обратный. Данные линий взяты через 1024 такта, ползунок читает точную длину в каждый целый такт. При смене слова масштаб высоты подстраивается.</small></figure>"""
script="""<script>const data="""+json.dumps(data,ensure_ascii=False,separators=(',',':'))+""";
const el=id=>document.getElementById(id),W=el("word"),T=el("time"),N=1048576,colors=['','#164fae','#ae4800'];
function get(a,t){let l=0,r=a.length;while(l+1<r){let m=(l+r)>>1;if(a[m][0]<=t)l=m;else r=m}return a[l][1]}
const X=t=>57+470*t/N;let scale=1;const Y=u=>236-194*u*u/scale;
function move(){let t=Number(T.value);el("age").textContent=t.toLocaleString('ru-RU');el('mark').setAttribute('x1',X(t));el('mark').setAttribute('x2',X(t));for(let i of [1,2]){let u=get(data[W.value][i],t);el('u'+i).textContent=u.toLocaleString('ru-RU');el('m'+i).setAttribute('cx',X(t));el('m'+i).setAttribute('cy',Y(u))}}
function draw(){let r=data[W.value];scale=1e6*Math.ceil(1.02*Math.max(...r.slice(1).map(a=>Math.max(...a.map(p=>p[1]))**2))/1e6);
let v='<text x="8" y="20">u², млн</text><path d="M163 14h25" stroke="#164fae" stroke-width="3"/><text x="196" y="20">вперёд</text><path d="M342 14h28" stroke="#ae4800" stroke-dasharray="6 3" stroke-width="3"/><text x="377" y="20">назад</text>';
for(let i=0;i<=4;i++){let x=X(i*N/4),y=236-194*i/4;v+='<path d="M57 '+y+'H527 M'+x+' 42V236" stroke="#dee4ec"/><text text-anchor="end" x="48" y="'+(y+5)+'">'+(scale*i/4e6).toLocaleString('ru-RU')+'</text>';if(i<4)v+='<text text-anchor="middle" x="'+x+'" y="261">'+(i*N/4).toLocaleString('ru-RU')+'</text>'}
v+='<text text-anchor="end" x="545" y="261">1 048 576</text>';
for(let i of [1,2]){let points=[];for(let t=0;t<=N;t+=1024)points.push(X(t).toFixed(2)+','+Y(get(r[i],t)).toFixed(2));v+='<polyline fill="none" stroke="'+colors[i]+'" stroke-width="2.7" stroke-dasharray="'+(i==1?'none':'8 4')+'" points="'+points.join(' ')+'"/>'}
v+='<line id="mark" y1="40" y2="236" stroke="#162944" stroke-width="1.4"/>';for(let i of [1,2])v+='<circle id="m'+i+'" r="5" fill="'+colors[i]+'" stroke="white" stroke-width="1.5"/>';
el('chart').innerHTML=v;move()}
el('still').hidden=true;el('plot').hidden=false;W.onchange=draw;T.oninput=move;draw()</script>"""
still=(R/'code/odd.svg').read_text().replace('width="1100" height="564" ','').replace('id="mark"','id="smark"').replace('id="m1"','id="sm1"').replace('id="m2"','id="sm2"')
plot='<figure id="still"><figcaption>Слово 233 со 101 нулём · квадрат длины по тактам</figcaption>'+still+'<small>На такте 1 048 576 прямая длина равна 2323, обратная 1495. Для переключения входов откройте HTML в браузере с JavaScript.</small></figure>'+plot
(R/'Transfer_2330.html').write_text(head+doc.replace('<!--PLOT-->', '<section id="trajectories">'+plot+'</section>')+'</main>'+script+'</html>')
