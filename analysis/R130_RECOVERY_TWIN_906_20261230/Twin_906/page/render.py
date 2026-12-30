from pathlib import Path
import json,subprocess,csv,re
p=Path(__file__).resolve().parents[1]
body=subprocess.check_output(['pandoc','--from','markdown-smart','--to','html5','--wrap=none',str(p/'REPORT.md')],text=True)
data={r['t']:[r[k] for k in ('X','DX','Y','DY')] for r in csv.DictReader(open(p/'results/short.csv'))}
assert len(data)==29
template=(p/'page/page.html').read_text()
body=body.replace('<table>','<div class="wrap"><table>').replace('</table>','</table></div>')
part=(p/'page/panel.html').read_text().replace('@@DATA@@',json.dumps(data))
assert '<!--INTERACTIVE-->'in body
page=template.replace('@@BODY@@',body.replace('<!--INTERACTIVE-->',part))
(p/'Twin_906.html').write_text(page)
