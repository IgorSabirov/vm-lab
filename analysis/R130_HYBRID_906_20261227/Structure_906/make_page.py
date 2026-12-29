"""Optional report build with pandoc. The included HTML runs offline."""
import json, csv, subprocess
from pathlib import Path
body=subprocess.check_output(['pandoc','--from=markdown+tex_math_dollars','--to=html5','--mathml','Structure_906.md'],text=True)
rows=list(csv.DictReader(open('46.csv')))
panel="""<section class="viewer">
<small>ОПЫТ 46 &nbsp; / &nbsp; 38 ПЕРЕХОДОВ</small>
<h3>Кто встречается и кто меняет цвет</h3>
<p>Выберите направление от старта и номер шага. Носители сохраняют номера при всех перестройках. Числа в кружках показывают их текущие цвета.</p>
<div class="strip"><button id="forward" aria-pressed="true">Вперёд</button><button id="backward" aria-pressed="false">Назад</button>
<b id="moment"></b></div>
<div class="strip"><button id="prev" aria-label="На шаг ближе к старту">−</button><input aria-label="Номер шага" id="tick" type="range" min="0" max="18" value="1"><button id="next" aria-label="На шаг дальше от старта">+</button></div>
<div class="words" id="masks"></div><div id="carriers"></div>
<div id="summary" aria-live="polite"></div>
<details><summary>Как читать схему</summary><p>A и B — порты. Встреча относится к подшагу изменения цвета. Вперёд он выполняется после перестройки и переноса, назад — первым. Слова над носителями показывают маски вершин. Равенство означает совпадение цветов, а активная пара состоит из цветов 1 и 2.</p></details>
</section>"""
page="""<!doctype html><html lang="ru"><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>906 · Третий цвет и третий носитель</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f6f6f3;color:#18263a;font:17px/1.58 system-ui,sans-serif}article{max-width:930px;padding:38px clamp(14px,5vw,52px) 76px;margin:auto;background:white;border-top:6px solid #135c73}h1,h2,h3{line-height:1.17;letter-spacing:-.028em;text-wrap:balance}h1{font-size:clamp(32px,5vw,54px);margin:.15em 0 .45em}h1+p{color:#185873;font-size:.9em}h2{margin:2em 0 .65em;border-top:1px solid #d6dfe4;padding-top:1em;font-size:1.6em}h3{margin:1.5em 0 .55em;font-size:1.21em}p,li{overflow-wrap:anywhere}code{font-size:.9em;background:#f0f4f6;border-radius:4px;padding:2px 4px}table{border-collapse:collapse;width:100%;font-size:.91em;line-height:1.35;font-variant-numeric:tabular-nums}td,th{text-align:left;padding:.65em .7em;border-bottom:1px solid #dbe4eb}th{background:#edf3f7}tr:nth-child(even){background:#f8f9fb}.table{overflow:auto;margin:1em 0}math[display=block]{overflow-x:auto;display:block;max-width:100%;padding:.75em .2em;text-align:center}math{font-size:1.07em}
.viewer{background:#112b42;color:#f8fcff;margin:1.7em 0;padding:clamp(14px,4vw,30px);border-radius:16px}.viewer p{font-size:.9em;line-height:1.45;color:#dae6f4}.viewer h3{margin-top:.5em;font-size:1.4em}.viewer small{font-size:.73em;letter-spacing:.12em;color:#a1dbe9}.strip{display:flex;gap:.4em;align-items:center;margin:.75em 0}button{color:#e9f7ff;background:#224761;border:1px solid #6e92a8;font:inherit;font-size:.9em;min-width:42px;min-height:40px;padding:.35em .78em;border-radius:7px;cursor:pointer}button[aria-pressed=true]{background:#c4f1ff;color:#142f44;border-color:#c4f1ff}button:disabled{opacity:.4;cursor:auto}#moment{margin-left:auto;font-variant-numeric:tabular-nums}input{min-width:0;flex:1;accent-color:#a5e5ff}#carriers{display:grid;grid-template-columns:repeat(3,1fr);gap:7px}.card{padding:12px 0;border:1px solid #51748c;border-radius:10px;text-align:center;font-size:.87em;background:#18384d}.meet{border-color:#ffcd78;background:#324451}.dots{display:flex;align-items:center;gap:5px;justify-content:center;margin:10px auto}.dot{border-radius:50%;display:inline-grid;place-items:center;width:32px;height:32px;font-weight:750;color:#12283a}.d1{background:#bce9ff}.d2{background:#ffce81}.d3{background:#fff;outline:2px solid #fff;outline-offset:2px}.card em{font-style:normal;font-size:.83em;color:#e8eff8}.meet em{color:#ffdb98}.words{padding:.6em 0 1em;font:600 1em monospace;color:#e5f5ff;text-align:center}#summary{margin:1.25em 0 .8em;font-size:.92em;line-height:1.55}.viewer summary{cursor:pointer;font-size:.85em;color:#bfeaff}
@media(max-width:520px){body{font-size:15.5px}article{padding-top:22px}.dot{width:25px;height:25px}.dots{gap:5px}.viewer button{padding:.35em .55em}.viewer .card{font-size:.82em}td,th{padding:.5em}table{min-width:360px}}
@media print{article{padding:0}h2,h3{break-after:avoid}table,section{break-inside:avoid}.viewer{print-color-adjust:exact}.strip,details{display:none}}
</style><article>"""
body=body.replace('<table','<div class="table"><table').replace('</table>','</table></div>')
body=body.replace('<h2 ',panel+'<h2 ',1)
page+=body+"""</article><script>const rows="""+json.dumps(rows)+""";
const el=id=>document.getElementById(id);
let sign=1;
function display(){
 const t=Number(el('tick').value),r=rows[t+(sign<0?19:0)];
 el('moment').textContent=r.t+' → '+r.end;
 el('forward').setAttribute('aria-pressed',sign>0);
 el('backward').setAttribute('aria-pressed',sign<0);
 el('prev').disabled=(t===0);el('next').disabled=(t===18);
 el('masks').textContent=r.before+' → '+r.after+'   ·   N '+r.N+' → '+r.N_end;
 let cards='',changes=[];
 for(let i=0;i<3;i++){
  const a=r.colors[i],b=r.colors_end[i],meet=r.contacts[i]==='1';
  cards+='<div class="card '+(meet?'meet':'')+'"><b>№ '+i+' · '+('AAB'[i])+'</b><div class="dots"><span class="dot d'+a+'">'+a+'</span> → <span class="dot d'+b+'">'+b+'</span></div><em>'+(meet?'встреча':'свободен')+'</em></div>';
  for(let j=i+1;j<3;j++){
   const pair=i+' и '+j;
   const u=r.colors[j],v=r.colors_end[j];
   if((a===u)!==(b===v))changes.push('У '+pair+' цвета '+(b===v?'совпали.':'разошлись.'));
   const active=(c,d)=>c!==d && c!=='3' && d!=='3';
   if(active(a,u)!==active(b,v))changes.push('У '+pair+(active(b,v)?' возникла':' распалась')+' активная пара.');
  }
 }
 el('carriers').innerHTML=cards;
 el('summary').textContent=(r.edge_AB?'Встречаются '+r.edge_AB[0]+' и '+r.edge_AB[1]+'. ':'Встреч нет. ')+(changes.join(' ')||'Равенство цветов и наличие активных пар не изменились.');
}
el('tick').oninput=display;
el('forward').onclick=()=>{sign=1;display()};el('backward').onclick=()=>{sign=-1;display()};
el('prev').onclick=()=>{el('tick').stepDown();display()};el('next').onclick=()=>{el('tick').stepUp();display()};display();
</script></html>"""
Path('Structure_906.html').write_text(page)
