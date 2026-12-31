"""Plot an observed route in its own crystal plane. Distances are in sigma."""
from html import escape
from phase import P,frame,source
import numpy as np,csv
p=P/'out'
retained={(r['tag'],r['c'],r['a'],r['b']) for r in csv.DictReader((p/'persistence.csv').open()) if r['mode']=='removed' and r['step']=='0.001' and r['seen']=='21'}
rows=[r for r in csv.DictReader((p/'targets.csv').open()) if r['linked']=='1' and (r['tag'],r['c'],r['a'],r['b']) in retained]
if not rows:raise SystemExit
r=max(rows,key=lambda r:(float(r['d']),-int(r['a']),-int(r['b'])))
tag=r['tag'];x,y=source(tag,'','')
route=np.array([list(map(int,t.split('/'))) for t in r['route'].split()])
def draw(x,y,route,m,depth,title,subtitle,prior,current):
    start,finish=route[0,0],route[-1,0];m=len(x)
    _,n,_=frame(x,start)
    n*=np.sign((x[route[0,1]]-x[start])@n)
    D=y[finish]-y[start];e=D-(n@D)*n;e/=np.linalg.norm(e);v=np.cross(n,e)
    L=D@e;S=min(690/(L+3.2),405/6.6)
    xy=(y-y[start])@np.array([e,-v]).T*S+[375-L*S/2,342]
    h=(y-x[start])@n
    parts=[];add=parts.append
    H=max(655,395+len(route)*39)
    add(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1170 {H}" width="1170" height="{H}">')
    add(f'<rect width="1170" height="{H}" fill="#ffffff"/><g font-family="DejaVu Sans, sans-serif" fill="#132d46">')
    def label(x,y,s,size=17,bold=False,col='#132d46',align='start'):
     add(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{700 if bold else 400}" fill="{col}" text-anchor="{align}">{escape(str(s))}</text>')
    def line(a,b,color,width):
     add(f'<line x1="{a[0]:.2f}" y1="{a[1]:.2f}" x2="{b[0]:.2f}" y2="{b[1]:.2f}" stroke="{color}" stroke-width="{width}" stroke-linecap="round"/>')
    def atom(pt,old,radius):
     x0,y0=pt
     if old:add(f'<circle cx="{x0:.2f}" cy="{y0:.2f}" r="{radius}" fill="#ffffff" stroke="#9c5414" stroke-width="2.4"/>')
     else:add(f'<rect x="{x0-radius:.2f}" y="{y0-radius:.2f}" width="{radius*2}" height="{radius*2}" rx="2" fill="#10599a"/>')
    label(34,45,title,29,True)
    label(34,78,subtitle,17)
    add('<rect x="26" y="104" width="712" height="464" rx="11" fill="#f3f7fa"/>')
    for i,(a,b) in enumerate(xy):
     if abs(h[i])<.45 and 42<a<720 and 122<b<550:atom((a,b),i<m,6.5)
    for i,j in zip(route[:-1,0],route[1:,0]):
     line(xy[i],xy[j],'white',9);line(xy[i],xy[j],'#182f47',4)
    for j,i in enumerate(route[:,0]):
     a,b=xy[i]
     atom((a,b),i<m,13)
     label(a,b+5,j+1,14,True,'#9c5414' if i<m else 'white','middle')
    line((52,539),(52+S,539),'#132d46',3)
    label(65+S,545,'1σ',16,True)
    label(773,135,'ID атомов в звеньях',21,True)
    for a,s in zip([790,870,983,1091],['№','центр','фланг +','фланг −']):label(a,175,s,16,True,align='middle')
    for j,tr in enumerate(route):
     row=215+j*39;label(790,row,str(j+1),16,True,align='middle')
     for a,i in zip([870,983,1091],tr):label(a,row,str(i),17,True,'#9c5414' if i<m else '#10599a','middle')
    row=240+len(route)*39
    label(773,row,'Конечная тройка',17,True)
    label(773,row+31,'Ближайший старый атом',16)
    label(773,row+61,f"{float(depth):.3f}σ".replace('.',',')+'   >   2,30σ',21,True)
    atom((43,H-54),True,7);label(64,H-48,prior,16)
    atom((223,H-54),False,7);label(244,H-48,current,16)
    line((381,H-54),(418,H-54),'#182f47',4);label(430,H-48,'Связанные центры ГПУ',16)
    label(34,H-17,'Показаны атомы в полосе |h| < 0,45σ и все центры выбранного пути. Номера звеньев обозначают порядок обхода.',14)
    add('</g></svg>')
    return '\n'.join(parts)+'\n'
(p/'route.svg').write_text(draw(x,y,route,len(x),r['d'],'2m100   |   Продолжение двойниковой границы в G4',
    'Конец роста перед удалением осколка. Проекция на плоскость исходного центра.','Осколок G3','Подача G4'))
from double import trajectory,g5path,fit
a,b,ids,X=trajectory();route=g5path()
c=fit(a,b,150,'local')
d=np.linalg.norm(b[route[-1],None]-b[:len(a)],axis=2).min()
(p/'route5.svg').write_text(draw(c,b,route,len(a),d,'2m100   |   Продолжение границы в G5 при R = 8,10σ',
    'Инверсия, шаг 0,004. Центр 1260 после отделения стал центром 150. Совмещение по 12 соседям.','Осколок G4','Подача G5'))
