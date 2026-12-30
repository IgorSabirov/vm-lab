"""Small static figure for GitHub. Read only the two published tables."""
from pathlib import Path
import csv
p=Path(__file__).resolve().parent/'results'
def rows(name):
    with (p/(name+'.csv')).open() as f:return list(csv.DictReader(f))
d=rows('envelope')
q=next(x for x in rows('mechanical') if x['case']=='physical' and x['cycle']=='42' and x['method']=='ticks')
svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 770 586" role="img"><title>Охват приборов и семь фазовых гармоник M1</title><rect width="770" height="586" rx="12" fill="#f5f8fb"/>']
def text(x,y,label,size=15,anchor='start',color='#19344a',weight=400):
    svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="DejaVu Sans, sans-serif" font-size="{size}" font-weight="{weight}" fill="{color}">{label}</text>')
def line(x,y,b,v,c='#ced8e1',w=1,dash=''):
    dash=f' stroke-dasharray="{dash}"' if dash else ''
    svg.append(f'<line x1="{x}" y1="{y}" x2="{b}" y2="{v}" stroke="{c}" stroke-width="{w}"{dash}/>')
blue='#12558f';rust='#a23d05'
text(26,36,'Видео  ·  нижняя оценка для 20 и верхняя для 32',22,weight=700)
text(27,62,'Минимум и максимум по 8 способам чтения одних и тех же кадров',16)
X=lambda i:78+49*i
Y=lambda y:86+1560*(1-float(y))
for t in [1,.975,.95,.925,.90]:
    y=Y(t);line(70,y,730,y,'#6a7581' if t==.95 else '#ced8e1',1.4,'4 3' if t==.95 else '')
    text(63,y+5,str(t).replace('.',','),14,'end')
for i,r in enumerate(d):
    x=X(i)
    if i%2==0 or i==13:text(x,264,str(int(float(r['end_s']))),14,'middle')
    for key,c in [('minR20',blue),('upperR32',rust)]:
        y=Y(r[key])
        if i:line(X(i-1),Y(d[i-1][key]),x,y,c,3,'6 4' if c==rust else '')
        svg.append(f'<circle cx="{x}" cy="{y}" r="4" fill="{c}"/>' if c==blue else f'<rect x="{x-4}" y="{y-4}" width="8" height="8" fill="{c}"/>')
text(736,264,'с',15)
line(72,291,112,291,blue,3);text(120,296,'минимум R для 20',16,color=blue)
line(347,291,393,291,rust,3,'6 4');text(401,296,'верхняя граница R для 32',16,color=rust)
line(26,318,744,318)
text(26,353,'Упругая M1  ·  такт 42  ·  семь маятников',22,weight=700)
text(26,380,'Модули фазовых моментов по тикам центра, шкала от 0 до 1',16)
for v in [0,.5,1]:
    y=535-123*v;line(67,y,733,y);text(55,y+5,str(v).replace('.',','),14,'end')
for m in range(1,8):
    x=112+96*(m-1);r=float(q['R'+str(m)]);h=123*r;c=blue if m!=7 else rust
    svg.append(f'<rect x="{x-27}" y="{535-h}" width="54" height="{h}" fill="{c}"/>')
    text(x,526-h,f'{r:.3f}'.replace('.',','),15,'middle',c,700)
    text(x,559,'m = '+str(m),15,'middle')
svg.append('</svg>')
(p/'overview.svg').write_text('\n'.join(svg)+'\n')
