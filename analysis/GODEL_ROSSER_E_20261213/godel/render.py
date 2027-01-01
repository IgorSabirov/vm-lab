"""Build MathML and XeLaTeX from Note.md using Pandoc."""
from pathlib import Path
import subprocess as sp
import shutil
import os
os.chdir(Path(__file__).parent)
texts=Path('Note.md').read_text().split('<!--page-->')
toc=['Постановка','Восстановление','Геометрия C1','Кольцо C2','Арифметика','Ветвление','Симметрия','Доказуемость','Покрытие и C1','Функция Римана','Порядок нуля','Запрет на замыкание','Непротиворечивость','Эквивалентность','Логика GR','Сравнение','Три точки','Подсчёт','Атомы','Арифметический смысл','Литература','Сертификаты','Проверка','Порядок доставки','Источники']
page=[]
assert len(toc)==len(texts)
for i,(title,src) in enumerate(zip(toc,texts),1):
    r=sp.run(['pandoc','--from=markdown-smart','--to=html5','--mathml','--wrap=none'],text=True,input=src.strip()+'\n',capture_output=True,check=True)
    if r.stderr:print(r.stderr)
    page.append(f'''<section class="pg p{i}"><header><b>Математические заметки</b><span>{title}</span></header>
    <main>{r.stdout}</main>
    <footer><span>Самотождественность и пределы самоописания</span><strong>{i:02} / {len(texts):02}</strong></footer></section>''')
html='''<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Самотождественность и пределы самоописания</title><style>'''+Path('style.css').read_text()+'</style><body>'+''.join(page)+'</body></html>'
Path('Note.html').write_text(html)
import re
parts=[Path("front.tex").read_text()]
sizes=[(10.85, 15.0), (10.85, 15.05), (11.05, 15.3), (10.92, 15.05), (10.82, 15.2), (11.05, 15.4), (10.93, 15.3), (10.3, 13.87), (10.86, 14.7), (10.48, 14.15), (10.56, 14.5), (10.9, 15.3), (10.85, 15.0), (11.15, 15.65), (11.25, 15.95), (11.05, 15.6), (10.97, 15.2), (10.95, 15.35), (10.9, 15.2), (11.15, 15.7), (10.65, 14.8), (10.7, 14.8), (10.55, 14.55), (10.9, 14.9), (10.5, 14.3)]
for i,(title,src) in enumerate(zip(toc,texts)):
    s=sp.run(['pandoc','-f','markdown-smart','-t','latex','--wrap=none'],text=True,input=src.strip()+'\n',capture_output=True,check=True).stdout
    s=re.sub(r'\\label\{[^}]+\}', '',s)
    s=s.replace(r"\begin{longtable}",r"{\small\sffamily\begin{longtable}").replace(r"\end{longtable}",r"\end{longtable}}")
    if i==24:s=s.replace("{[}1{]}",r"\fontsize{9.0}{11.7}\selectfont\setlength{\parskip}{3pt}{[}1{]}")
    if i: parts.append(r"\clearpage")
    parts.append(r'\pagefmt{%s}{%s}{%s}'%(title,*sizes[i]))
    parts.append(s)
    parts.append(r'\par\typeout{MARK '+str(i+1)+r': \the\pagetotal / \the\pagegoal}')
parts.append(r'\end{document}')
Path('paper.tex').write_text('\n'.join(parts))

