from pathlib import Path
import subprocess,json,re,csv
def data(n):return list(csv.DictReader(open('results/'+n+'.csv')))
leg={r['code']:r for r in data('candidates')}
neg={r['law']:(r['x'],r['y']) for r in data('cycles8')}
def key(k,j):return {'123':'a','132':'b','213':'c'}[leg[k]['solo'+j]]
book={r['code']:[key(r['code'],j)for j in 'AB']+list(neg.get(r['code'],('','')))for r in data('direct')}
g=Path('results/fit.txt').read_text().strip()
keys=sorted(book,key=lambda k:book[k])
opt=''.join('<option value="'+k+'"'+(' selected'if k==g else '')+'>'+book[k][0]+' · '+book[k][1]+'　'+k+'</option>' for k in keys)
body=subprocess.check_output(['pandoc','-f','gfm','-t','html5','--wrap=none','REPORT.md'],text=True)
body=body.replace('<table','<div class="scroll"><table').replace('</table>','</table></div>')
body=re.sub(r'<colgroup>.*?</colgroup>','',body,flags=re.S)
anchors=re.findall('<h2 id="([^"]+)">',body);assert len(anchors)==8
nav='<nav>'+''.join('<a href="#'+k+'">'+name+'</a>'for k,name in zip(anchors,['Власов','Кольцо','Пара','Два пути','Данные','Рост','Итог','Источники']))+'</nav>'
panel='<section><h3>Проверка девяти таблиц</h3><label for="law">Выберите действия A и B из таблицы a, b, c</label><br><select id="law">'+opt+'</select><p id="mainline"></p><p aria-live="polite" id="explain"></p><noscript>Список всех примеров находится в results/cycles8.csv.</noscript></section>'
body=body.replace('<h2 id="'+anchors[4]+'">',panel+'<h2 id="'+anchors[4]+'">')
script='const book='+json.dumps(book)+';\n'+Path('code/panel.js').read_text()
css="""*{box-sizing:border-box}html{background:#f5f4ee;color:#182739;font:17px/1.62 system-ui,sans-serif}body{max-width:938px;margin:0 auto;padding:0 27px 90px}main{background:white;border:1px solid #d9dfe6;border-top:6px solid #204789;padding:18px clamp(15px,5vw,56px) 48px}h1,h2,h3{line-height:1.18;letter-spacing:-.025em;color:#132e57}h1{font-size:clamp(30px,5vw,47px);margin-bottom:14px}h2{border-top:2px solid #344f79;margin-top:2em;padding-top:1em;font-size:clamp(24px,3.6vw,32px)}h3{font-size:22px;margin-top:1.7em}nav{display:flex;gap:6px;flex-wrap:wrap;margin:18px 0}nav a{color:#204789;text-decoration:none;background:#fff;border:1px solid #bfc7d3;border-radius:4px;padding:4px 11px;font-size:14px}a{color:#184997;text-underline-offset:3px}nav a:hover,nav a:focus{background:#e5edfa}p,li{overflow-wrap:anywhere}blockquote,section{margin:1.2em 0;padding:.8em 1em;background:#edf3fb;border-left:4px solid #204789;color:#102e58}blockquote p{margin:0}section{background:#fff5e7;border-color:#b2611d}section h3{margin:4px 0 .7em}select{font:16px ui-monospace,monospace;padding:9px;margin-top:.7em;border:1px solid #8d5736;background:white;border-radius:6px;max-width:100%}#mainline{font-weight:700}li+li{margin-top:10px}table{border-collapse:collapse;width:100%;font-size:.91rem;line-height:1.4;font-variant-numeric:tabular-nums}.scroll{overflow-x:auto}th,td{padding:9px 11px;text-align:left;border-bottom:1px solid #d4dfee}th{background:#213f6b;color:white}tr.even{background:#f4f7fa}td:not(:first-child){min-width:55px} @media(max-width:600px){html{font-size:16px}body{padding:0 6px 45px}main{padding:10px 15px 24px}td,th{padding:7px}nav{margin:7px 0}}@media print{html,main{background:white;font-size:11pt}nav,section{display:none}main,body{padding:0;border:none;max-width:none}h2,h3{break-after:avoid}table,blockquote{break-inside:avoid}th{background:white;color:#132e57}.scroll{overflow:visible}}"""
Path('Join_906.html').write_text('<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>906 · Два метронома и правило Власова</title><style>'+css+'</style><body>'+nav+'<main>'+body+'</main><script>'+script+'</script></body></html>')
