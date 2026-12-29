"""Single, self-contained report. Build from this directory with Pandoc."""
from pathlib import Path as P
import subprocess,json,csv,html,re
def md(key,name):
    body=P(name).read_text().replace('$U_\\checkmark$','$U_{\\checkmark}$')
    s=subprocess.run(['pandoc','-f','markdown+tex_math_dollars-smart','-t','html5','--mathml','--wrap=none','--id-prefix',key+'-'],input=body,text=True,capture_output=True,check=True)
    assert 'Could not convert' not in s.stderr,s.stderr
    return re.sub('<colgroup>.*?</colgroup>','',s.stdout,flags=re.S).replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>')
parts=[('main','Выводы','REPORT.md'),('native','16 вершин','ring_protocol.md'),('limits','Границы передачи','limits.md'),('contact','Один контакт','contact/PROOF.md'),('bound','До ветвления','horizon/PROOF.md'),('max','Точный максимум','exact/PROOF.md'),('rays','Обратные лучи','rays/PROOF.md'),('period','Полный возврат','periods/REPORT.md'),('class','Четыре класса','periods/COUNTS.md'),('phase','Циклы и фаза','cycle/REPORT.md'),('lemma','Лемма 4','lemma/PROOF.md'),('replay','Проверка','README.md')]
chapters={k:md(k,f) for k,t,f in parts}
intro="""<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>906 · Стрела и передача кутрита</title><style>
*{box-sizing:border-box}html{scroll-padding-top:4rem;background:#f5f6f8;color:#132738}body{margin:0;font:17px/1.58 system-ui,Arial,sans-serif}main,.wrap{width:min(940px,92%);margin:auto}header{background:#102b40;color:#f6fcff;padding:42px 0 35px}header b,.tag{letter-spacing:.15em;font-size:12px;text-transform:uppercase;color:#98ddcb}header h1{font-size:clamp(30px,5.5vw,49px);margin:10px 0 16px;letter-spacing:-.04em}header p{max-width:760px;color:#d5e4ed;margin:0}nav{position:sticky;top:0;background:#fff;border-bottom:1px solid #cbd4df;z-index:5}nav .wrap{display:flex;overflow-x:auto;gap:20px}nav a{white-space:nowrap;text-decoration:none;font-size:14px;font-weight:600;padding:13px 0}a{color:#07568a}h1,h2,h3{line-height:1.19;letter-spacing:-.025em}h1{font-size:clamp(24px,4vw,34px);margin:0 0 24px}h2{font-size:clamp(21px,3vw,26px);margin:38px 0 12px}h3{font-size:20px;margin-top:28px}section{padding:34px 0;border-bottom:1px solid #bbc8d4}section p{max-width:84ch}li{margin:.5em 0}ul,ol{padding-left:1.5em}math{font-size:1.04em}math[display=block]{display:block;margin:18px 0;overflow-x:auto;padding:10px 0;text-align:left}math[display=inline]{max-width:100%;overflow-x:auto;vertical-align:middle}pre,code{font: .92em/1.55 ui-monospace,Consolas,monospace;background:#e4ecf2;border-radius:5px;overflow-wrap:anywhere}pre{padding:12px;overflow:auto}code{padding:.08em .2em}blockquote{margin:22px 0;background:#e2eeed;border-left:3px solid #1a6d62;padding:4px 14px}.scroll{overflow-x:auto;margin-top:17px}table{border-spacing:0;width:100%;background:white;font-size:.9em;line-height:1.4;text-align:left}th{background:#dfebf1;color:#1b3e54}th,td{padding:10px;border-bottom:1px solid #d5e2eb;min-width:60px}th:first-child,td:first-child{padding-left:14px}thead tr{vertical-align:bottom}td{font-variant-numeric:tabular-nums}td p{margin:0}tr:hover{background:#e7f4f4}.top{display:flex;justify-content:space-between;margin-bottom:14px}.top a{font-size:14px}.tag{color:#12675d}.panel{border:1px solid #c4d9db;border-radius:14px;margin:28px 0 0;background:white;padding:21px}.panel h2{margin:0 0 14px}.panel input{width:min(460px,87%);accent-color:#12675d;vertical-align:middle;margin:0 8px 0 0}.panel b{font-size:20px;color:#125262}.panel select,.panel button{font:inherit;font-weight:600;border:1px solid #87aaba;background:#f1f7fa;padding:6px 10px;color:#16334e;border-radius:6px}.stats{display:grid;grid-template-columns:repeat(3,1fr);gap:12px;margin:18px 0}.stats div{padding:10px 14px;border-left:3px solid #12675d;background:#eef5f5}.stats span,.note{display:block;color:#435c6d;font-size:14px;overflow-wrap:anywhere}.stats b{font-size:clamp(17px,3vw,24px);font-variant-numeric:tabular-nums}.panel p{margin:12px 0 0}.panel[hidden]{display:none}footer{padding:26px 0 60px} @media(max-width:620px){body{font-size:16px}.stats{grid-template-columns:1fr}.panel{padding:15px}.stats div{display:flex;justify-content:space-between;align-items:center}.stats span{max-width:46%}math{font-size:.99em}}
@media print{nav,.top a,.panel{display:none!important}section{break-before:page}section#main{break-before:auto}table,tr,math{break-inside:avoid}.scroll,math[display=block]{overflow:visible}body{font-size:11pt;background:white}header{color:#132738;background:white}header p{color:#132738}th,td{font-size:9pt;min-width:0}a{color:#132738}}
</style></head><body id="top"><header><div class="wrap"><b>Серия 906 &nbsp; / &nbsp; 29.12.2026</b><h1>Стрела и передача кутрита</h1><p>Однозначные траектории, точные периоды и передача состояния в полном обратимом кольце Арриги–Власова</p></div></header>"""
navigation='<nav><div class="wrap">'+''.join(f'<a href="#{k}">{t}</a>' for k,t,f in parts)+'</div></nav><main>'
arrow="""<div hidden class="panel" id="a"><h2>Длина кольца и срок ветвления</h2><label for="nn">Вершин &nbsp;<b id="nnv">8</b></label><br><input id="nn" type="range" min="1" max="64" value="8" step="1">
<div class="stats"><div><span>Точный максимум</span><b id="tmax"></b></div><div><span>Обратные лучи</span><b id="rtot"></b></div><div><span>Доля среди смешанных</span><b id="freq"></b></div></div><p id="sample"></p><span id="method" class="note"></span></div>"""
native="""<div hidden class="panel" id="b"><h2>Как меняется выход при смене метки</h2><label>Первый центр <select id="first"></select></label> &nbsp; <label>Второй центр <select id="second"></select></label><p id="raw"></p><p id="fix"></p><p class="note">Вход равен α|00⟩ + β|01⟩ + γ|10⟩. Метки задают физические цвета. Вывод рассчитан из полных именованных амплитуд. Вклад каждого исхода равен 1/16.</p></div>"""
chapters['main']=chapters['main'].replace('<h2 ',arrow+'<h2 ',1)
chapters['native']=chapters['native'].replace('<h2 ',native+'<h2 ',1)
body=''.join(f'<section id="{k}"><div class="top"><span class="tag">{i:02} / {t}</span><a href="#top">К началу ↑</a></div>'+chapters[k]+'</section>' for i,(k,t,f) in enumerate(parts,1))
rows=list(csv.DictReader(open('rays/data/counts.csv')))
table=json.load(open('data/native.json'))['at3_receiver_index_and_exponent_i']
js="""
const el=k=>document.getElementById(k),put=(k,s)=>el(k).textContent=s;
function arrow(){
  const n=Number(el("nn").value),row=R[n-1],k=Math.floor(n/2);
  put("nnv",n);put("tmax",n<7?[2,4,4,8,7,12][n-1]:k*(k+1)-(n%2===0?1:0));
  put("rtot",row.total.length>10?Number(row.total).toExponential(4):row.total);
  put("freq",n===1?"0":Number(row.fraction_decimal).toExponential(4));
  put("sample","Число лучей и общее число смешанных слов при равных весах размеченных масок");
  put("method",row.total+" / "+row.mixed+" · "+(n<=6?"Полный перебор в обе стороны":n<=8?"Аналитический максимум и перебор кандидатов назад":"Аналитические формулы"));
}
function receiver(){
 let a=el("first").value,b=el("second").value,id=a+b,phase=["","i","−","−i"];
 let terms=[0,1,2].map(j=>{let [k,q]=K[j][id];return phase[q]+["α","β","γ"][j]+"|"+k.toString(2).padStart(2,"0")+"⟩"});
 put("raw","До поправок получатель имеет ("+terms.join(" + ").replaceAll("+ −","− ")+") / 4.");
 let f=x=>["X","Z","I","XZ"][parseInt(x,2)];
 put("fix","Поправка "+f(a)+" ⊗ "+f(b)+". На следующем такте длина равна "+(16+Number(a==="00")+Number(b==="00"))+".");
}
for(const id of ["first","second"]) {for(const [v,t] of [["00","11"],["01","13"],["10","31"],["11","33"]])el(id).add(new Option(t,v));el(id).onchange=receiver}
el("nn").oninput=arrow;arrow();receiver();el("a").hidden=false;el("b").hidden=false;
"""
end='</main><footer class="wrap"><a href="#top">К началу отчёта</a></footer><script>const R='+json.dumps(rows)+',K='+json.dumps(table)+';\n'+js+'</script></body></html>'
P('Compass_906.html').write_text(intro+navigation+body+end)

