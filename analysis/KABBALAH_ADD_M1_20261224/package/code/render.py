"""Build an offline Russian report and its print edition. Run on a working copy."""
from pathlib import Path
import csv,io,math,json,subprocess,sys,zipfile
import numpy as np
P=Path(__file__).resolve().parents[1]
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
def read(f):return list(csv.DictReader((P/'runs/independent'/f).open()))
ink='#142e40'; teal='#00766f';gold='#b25226';light='#b9cbd0';muted='#486575'
def txt(x,y,s,size=15,co=ink,w=550,align='middle'):
    return f'<text x="{x}" y="{y}" fill="{co}" font-size="{size}" font-weight="{w}" text-anchor="{align}">{s}</text>'
def line(x,y,u,v,co=light,sw=1.3,extra=''):
    return f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{co}" stroke-width="{sw}" {extra}/>'
def circle(x,y,r=5,co=teal):
    return f'<circle cx="{x}" cy="{y}" r="{r}" fill="{co}"/>'
def svg(h,s):return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 690 {h}" style="font-family:Arial,sans-serif">{s}</svg>'
def box(x,y,t,w=150,h=30,c=teal):
    return f'<rect x="{x-w/2}" y="{y-h/2}" width="{w}" height="{h}" rx="5" fill="{c}"/>'+txt(x,y+5,t,16,'#ffffff',600)
def tree():
    s=''
    for x,y,X,Y in [(345,21,126,74),(345,21,564,74),(126,74,564,74),(345,134,345,284),(126,117,126,235),(564,117,564,235),(126,166,564,166),(126,229,564,229),(126,229,345,284),(564,229,345,284)]:
        s+=line(x,y,X,Y,light,2)
    for x,y,t in [(345,21,'Кетер'),(126,74,'Бина'),(564,74,'Хохма'),(126,166,'Гвура'),(345,166,'Тиферет'),(564,166,'Хесед'),(126,229,'Ход'),(345,229,'Есод'),(564,229,'Нецах'),(345,284,'Малхут')]:
        s+=box(x,y,t,149,31,ink if y<100 or y==284 else teal)
    s+=box(345,93,'Даат  ·  ЗОН в АВИ',197,33,gold)+txt(345,126,'Сохраняемая связь',13,muted)
    s+=txt(126,108,'Има',14,muted)+txt(564,108,'Аба',14,muted)
    s+=txt(345,313,'Нуква',13,muted)
    return svg(321,s)
def star():
    s='';xy=[(345+139*math.sin(i*math.pi/3),165-139*math.cos(i*math.pi/3))for i in range(6)]
    for i,(x,y) in enumerate(xy):
        s+=line(x,y,*xy[(i+1)%6],light,1.3,'stroke-dasharray="4,4"')
        s+=line(x,y,*xy[(i+(2 if i%2==0 else -2))%6],teal if i%2==0 else gold,3.3)
    for i,(x,y) in enumerate(xy):
        s+=circle(x,y,19,teal if i%2==0 else gold)+txt(x,y+6,'318c42'[i],18,'#ffffff',700)
    for x,y,t,k in [(345,26,'Я  =  1 + 2',0),(465,95,'Отец',1),(465,235,'Мать',1),(345,304,'Она  =  8 + 4',0),(225,235,'Дочь',-1),(225,95,'Сын',-1)]:
        s+=txt(x+(28 if k>=0 else -28),y+6,t,17,ink,600,'start' if k>=0 else 'end')
    s+=txt(65,150,'384',23,teal,700)+txt(65,172,'3 → 8 → 4',14,teal)+txt(622,150,'12c',23,gold,700)+txt(622,172,'1 → 2 → c',14,gold)
    return svg(333,s)
def step():
    s=''
    for i,t in enumerate(['384','12c','069','438 ≃ 384']):
        x=85+i*173;s+=box(x,46,t,138,40,[ink,teal,gold,ink][i])
        if i<3:s+=txt(x+86,52,'→',24,muted)+txt(x+86,23,['I','Q','U'][i],15,muted)
        s+=txt(x,87,['вход','внутри шага','такт 1','такт 2'][i],14,muted)
    return svg(99,s)
def hidden():
    s=txt(9,20,'Последовательные наблюдения',15,ink,650,'start')+txt(680,20,'Доступные части из 12',14,teal,650,'end')
    for i,n in enumerate([4,8,10,11,12]):
        y=40+20*i;s+=txt(21,y+5,i+1,14,muted)
        for j in range(12):s+=f'<rect x="{50+47*j}" y="{y-6}" width="42" height="13" rx="2" fill="{teal if j<n else "#dce9eb"}"/>'
        s+=txt(647,y+5,str(n)+'/12',14,ink,600)
    return svg(136,s)
def phase():
    s=''
    for i,word in enumerate(('300418004','340810400')):
        s+=txt(10,36+i*26,word,14,ink,600,'start')
        for j in range(8):
            x=182+64*j
            if not i:s+=txt(x,12,'t = '+str(j),12,muted)
            s+=circle(x,31+26*i,7,teal if (j+2*i)%4==3 else '#d6e1e3')
    return svg(72,s)
def plot(vals,ticks,yt,ymin,ymax,xlabel,ylabel,colors,mark=None,h=200):
    x0,x1=62,675;y0,y1=32,h-34;N=len(vals[0])
    X=lambda i:x0+(x1-x0)*(i-1)/(N-1);Y=lambda q:y1-(y1-y0)*(q-ymin)/(ymax-ymin)
    s=txt(8,17,ylabel,14,ink,600,'start')
    for q in yt:s+=line(x0,Y(q),x1,Y(q),'#d6e2e5',1)+txt(x0-9,Y(q)+4,str(q).replace('.',','),12,muted,500,'end')
    for i in ticks:s+=txt(X(i),y1+18,str(i),12,teal if i==mark else muted,700 if i==mark else 450)
    if mark:s+=line(X(mark),y0,X(mark),y1,ink,1.2,'stroke-dasharray="3,4"')
    for values,c in zip(vals,colors):
        s+='<polyline fill="none" stroke="'+c+'" stroke-linejoin="round" stroke-width="2.5" points="'+' '.join(f'{X(i+1):.2f},{Y(k):.2f}' for i,k in enumerate(values))+'"/>'
        if mark:s+=circle(X(mark),Y(values[mark-1]),4.4,c)
    s+=txt(350,h-1,xlabel,12,muted,500)
    return svg(h,s)
B=read('bridge64.csv');E=read('energy.csv')
with zipfile.ZipFile(P/'inputs/M1_Rhythm.zip') as z:
    a=np.load(io.BytesIO(z.read('M1_Rhythm/runs/direct/long160.npz')))['Kpair']
def cover():
    return svg(89,''.join([box(103,33,'Отношение',184,39,ink),box(345,33,'Кольцо R130',184,39,teal),box(587,33,'Метрономы M1',184,39,gold),txt(224,41,'→',28,muted),txt(466,41,'→',28,muted),txt(103,75,'Рабочая гипотеза',14,muted),txt(345,75,'Точная динамика',14,muted),txt(587,75,'Численный опыт',14,muted)]))
charts={'TREE':tree(),'STAR':star(),'STEP':step(),'HIDDEN':hidden(),'PHASE':phase(),'COVER':cover(),
 'ENERGY':plot([[float(r[f]) for r in E]for f in ('common','relative')],[1,10,20,30,42,50,60,64],[0,500,1000,1500,2000],0,2000,'Такт центра','Энергия, мкДж',[teal,gold],42,194).replace('</svg>',txt(422,17,'Общая',14,teal,700)+txt(578,17,'Относительная',14,gold,700)+'</svg>'),
 'BRIDGE':plot([[float(r['delta_ms'])for r in B]],[1,10,20,30,38,50,60,64],[0,5,10,15,20],-1,23,'Номер тика k','Разность средних времён, мс',[teal],38,185),
 'BURST':plot([a[:4600]],[1,1000,2000,3000,3518,4100,4600],[0,200,400,600],0,600,'Номер окна длины T','Энергия относительного движения пары, мкДж',[gold],3518,153)}
print('bridge range',min(float(r['delta_ms']) for r in B),max(float(r['delta_ms']) for r in B))
sections=(P/'REPORT.md').read_text().split('<!-- page -->')
css="""*{box-sizing:border-box}body{margin:0;color:#142e40;background:#e9eef0;font:16px/1.425 Arial,'DejaVu Sans',sans-serif}article{max-width:210mm;margin:20px auto;background:white;padding:13mm 16mm 12mm;position:relative}header,footer{display:flex;justify-content:space-between;color:#496778;font:600 12px Arial;letter-spacing:.07em}header{border-top:3px solid #00766f;padding:11px 0 19px}footer{padding:10px 0 0;border-top:1px solid #cddade;margin-top:18px}h1,h2{font-weight:700;line-height:1.12;letter-spacing:-.025em}h1{font-size:31px;margin:1px 0 17px}h2{color:#006d67;font-size:20px;margin:19px 0 8px}p{margin:10px 0}strong{font-weight:700}em{font-style:normal}blockquote{border-left:4px solid #b25226;background:#f9f2e9;margin:15px 0;padding:10px 14px;font-weight:600}blockquote p{margin:0}table{width:100%;border-collapse:collapse;line-height:1.3;font-size:.928em;font-variant-numeric:tabular-nums;margin:13px 0}th,td{padding:7px 8px;vertical-align:top;border-bottom:1px solid #dce5e7;text-align:left}th{background:#e1efef;color:#144e51}tr:nth-child(even){background:#f7f9fa}svg{display:block;width:100%;margin:9px auto 12px}a{color:#006b65;text-decoration:underline;text-decoration-thickness:1px;text-underline-offset:2px}main>p:last-child{color:#4c6472;font-size:.84em;line-height:1.4;overflow-wrap:anywhere}pre{white-space:pre-wrap;font:14px/1.42 monospace;background:#eaf1f4;padding:12px}nav{position:sticky;top:0;background:#153144;z-index:2;padding:9px 14px;text-align:center;color:white}select,button{border-radius:4px;padding:8px;border:0;background:white;max-width:79%;font-size:15px;color:#153144}button{cursor:pointer}.cover h1{font-size:41px;color:#112e42}.cover h1+p{color:#516876}.cover h2{font-size:23px}.panel{padding:14px;background:#e5f2ef;border-radius:5px;margin:10px 0}.panel input{width:100%;accent-color:#00766f}.panel output{display:block;font-weight:600}article{scroll-margin-top:60px}@media(max-width:640px){article{padding:20px 14px;margin:8px auto;overflow-wrap:anywhere}body{font-size:16px}.cover h1,h1{font-size:28px}th,td{padding:6px 4px;font-size:12.5px}header,footer{font-size:10px}table{display:block;overflow-x:auto}nav{padding:7px 4px}header{letter-spacing:.02em}svg{min-width:290px}}@page{size:A4;margin:0}@media print{body{background:white;-webkit-print-color-adjust:exact;print-color-adjust:exact}nav,.panel{display:none!important}article{width:210mm;min-height:296.9mm;margin:0;break-after:page}article:last-of-type{break-after:auto}footer{position:static}a{text-decoration:none}tr{break-inside:avoid}}"""
html='<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Каббалистическая карта, кольца Арриги и метрономы M1</title><style>'+css+'</style><body><nav><select aria-label="Раздел" id="jump" onchange="location.hash=this.value">'
for i,s in enumerate(sections,1):html+=f'<option value="p{i}">{i}. {s.strip().splitlines()[0][2:]}</option>'
html+='</select> <button onclick="print()">Печать</button></nav>'
for i,s in enumerate(sections,1):
    body=subprocess.check_output(['pandoc','-f','gfm','-t','html5','--wrap=none'],input=s.encode()).decode()
    for k,v in charts.items():
        if k=='BRIDGE':v+='<div class="panel"><label for="tick">Выберите тик центра</label><input type="range" min="1" max="64" id="tick" value="38"><output id="timing"></output></div>'
        body=body.replace('<p>[['+k+']]</p>',v)
    assert '[[' not in body
    category=next(label for end,label in [(1,'СВОДНЫЙ ОТЧЁТ'),(4,'КАРТА И ИСТОЧНИКИ'),(8,'КОЛЬЦА АРРИГИ'),(13,'ПЕРЕДАЧА ИНФОРМАЦИИ'),(15,'МЕХАНИКА M1'),(17,'ГРАНИЦЫ ВЫВОДА'),(18,'ВОСПРОИЗВЕДЕНИЕ')] if i<=end)
    html+=f'<article class="{"cover" if i==1 else ""}" id="p{i}"><header><span>И. А. САБИРОВ　 /　{category}</span><span>24.12.2026</span></header><main>{body}</main><footer><span>КАББАЛА　 /　 R130　 /　 M1</span><span>{i:02d}　 /　 18</span></footer></article>'
html+='<script>const A='+json.dumps(B)+''';const tick=document.querySelector('#tick'),timing=document.querySelector('#timing');
function refresh(){const r=A[+tick.value-1];const f=x=>(+x).toFixed(6).replace('.',',');timing.textContent='Тик '+r.k+' · 00609 — '+f(r.correlated_s)+' с · 04281 — '+f(r.uncorrelated_s)+' с · Δ = '+f(r.delta_ms)+' мс'}tick.addEventListener('input',refresh);refresh();
const nav=document.querySelector('#jump');window.addEventListener('scroll',()=>{for(const p of document.querySelectorAll('article'))if(p.getBoundingClientRect().top<140)nav.value=p.id});</script></body></html>'''
path=out/'Kabbalah_ADD_M1.html'
path.write_text(html)
from lxml import html as LH
from reportlab.pdfgen import canvas
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph,Table,TableStyle
from reportlab.lib.enums import TA_RIGHT
import re,html as ht
for tag,suf in [('D',''),('DB','-Bold')]:
    pdfmetrics.registerFont(TTFont(tag,'/usr/share/fonts/truetype/dejavu/DejaVuSans'+suf+'.ttf'))
pdfmetrics.registerFontFamily('D',normal='D',bold='DB',italic='D',boldItalic='DB')
W,H=A4;left=42;wid=W-2*left
c=canvas.Canvas(str(out/'Kabbalah_ADD_M1.pdf'),pagesize=A4)
c.setTitle('Каббалистическая карта, кольца Арриги и метрономы M1');c.setAuthor('Исследовательская программа И. А. Сабирова')
def label(x,y,t,sz,cl=ink,bold=False,anchor='start'):
    c.setFont('DB' if bold else 'D',sz);c.setFillColor(colors.HexColor(cl))
    {'middle':c.drawCentredString,'end':c.drawRightString,'start':c.drawString}[anchor](x,y,t)
def paint(e,y):
    h=float(e.get('viewbox').split()[-1]);sc=wid/690
    c.saveState();c.translate(left,y);c.scale(sc,sc)
    for item in e:
        a=item.attrib;u=lambda key:float(a.get(key,0));co=a.get('fill',ink)
        if item.tag=='text':
            label(u('x'),-u('y'),item.text or '',u('font-size')*.94,co,u('font-weight')>=600,a.get('text-anchor','start'))
        elif item.tag in ('circle','rect'):
            c.setFillColor(colors.HexColor(co))
            if item.tag=='circle':c.circle(u('cx'),-u('cy'),u('r'),fill=1,stroke=0)
            else:c.roundRect(u('x'),-u('y')-u('height'),u('width'),u('height'),u('rx'),fill=1,stroke=0)
        else:
            c.setStrokeColor(colors.HexColor(a['stroke']));c.setLineWidth(u('stroke-width'))
            if 'stroke-dasharray' in a:c.setDash(4,4)
            if item.tag=='line':c.line(u('x1'),-u('y1'),u('x2'),-u('y2'))
            if item.tag=='polyline':
                p=c.beginPath()
                for j,z in enumerate(a['points'].split()):
                    xx,yy=map(float,z.split(','));(p.lineTo if j else p.moveTo)(xx,-yy)
                c.drawPath(p)
            c.setDash()
    c.restoreState()
def escaped(s):
    s=re.sub('[א-ת]+',lambda m:m[0][::-1],s or '')
    return ht.escape(s,quote=False)
def rich(e):
    z=escaped(e.text)
    for child in e:
        u=rich(child)
        if child.tag=='strong':u='<b>'+u+'</b>'
        if child.tag=='a':u='<a href="'+ht.escape(child.get('href'),quote=True)+'" color="#00766f">'+u+'</a>'
        z+=u+escaped(child.tail)
    return z
def para(s,f,b=False,col=ink,ratio=1.36,right=False):
    return Paragraph(s,ParagraphStyle('p',fontName='DB' if b else 'D',fontSize=f,leading=f*ratio,textColor=colors.HexColor(col),alignment=TA_RIGHT if right else 0))
widths={1:[.33,.49,.18],3:[.18,.4,.42],4:[.08,.23,.45,.24],6:[[.71,.29],[.13,.20,.20,.47]],7:[.55,.23,.22],8:[.48,.26,.26],9:[.15,.15,.09,.21,.24,.16],11:[.49,.26,.25],12:[[.11,.15,.17,.24,.14,.19],[.12,.23,.31,.10,.10,.14]],13:[.15,.19,.25,.41],14:[.15,.28,.28,.29],15:[.25,.75],16:[[.22,.35,.43],[.12,.30,.32,.26]],17:[.24,.36,.40],18:[.48,.52]}
def make(e,k,sz,draw=False):
    y=H-67;nt=0
    for o in e.xpath('main/*'):
        typ=o.tag;v=wid;delta=0;gap=sz*.76
        if typ=='div':continue
        if typ=='svg':
            if draw:paint(o,y)
            y-=float(o.get('viewbox').split()[-1])*wid/690+gap;continue
        if typ=='table':
            ww=widths[k];ww=ww[nt] if isinstance(ww[0],list) else ww;nt+=1
            cells=[]
            for i,tr in enumerate(o.xpath('.//tr')):
                cells.append([para(rich(t),sz*.87,i==0,teal if not i else ink,1.27,'right' in (t.get('style')or'')) for t in tr])
            z=Table(cells,colWidths=[float(s)*v for s in ww])
            z.setStyle(TableStyle([('VALIGN',(0,0),(-1,-1),'TOP'),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f3f7f7')]),('BACKGROUND',(0,0),(-1,0),colors.HexColor('#dfefee')),('LINEBELOW',(0,0),(-1,-1),.4,colors.HexColor('#cbdcdd')),('TOPPADDING',(0,0),(-1,-1),sz*.39),('BOTTOMPADDING',(0,0),(-1,-1),sz*.4),('LEFTPADDING',(0,0),(-1,-1),5),('RIGHTPADDING',(0,0),(-1,-1),5)]))
        elif typ=='h1':z=para(rich(o),sz*(2.35 if k==1 else 1.84),True,ink,1.15);gap=sz*1.2
        elif typ=='h2':y-=3;z=para(rich(o),sz*1.19,True,teal,1.19);gap=sz*.6
        elif typ in ['blockquote','pre']:
            v-=24;delta=12;y-=7
            z=para(rich(o).replace('\n','<br/>') if typ=='pre' else rich(o),sz*.96,True,ink,1.31)
            gap+=9
        elif typ=='p':
            foot=o.getnext() is None
            z=para(rich(o),sz*(.83 if foot else 1),False,muted if foot else ink,1.30 if foot else 1.36)
        else:raise ValueError(typ)
        _,hh=z.wrap(v,10000)
        if draw:
            if delta:
                c.setFillColor(colors.HexColor('#f9f1e7'));c.rect(left,y-hh-6,wid,hh+12,stroke=0,fill=1)
                c.setFillColor(colors.HexColor(gold));c.rect(left,y-hh-6,3,hh+12,stroke=0,fill=1)
            z.drawOn(c,left+delta,y-hh)
        y-=hh+gap
    return y+gap
doc=LH.fromstring(html)
for k,e in enumerate(doc.xpath('//article'),1):
    size=11.3
    while make(e,k,size)<57 and size>8.5:size-=.1
    c.bookmarkPage('p'+str(k));c.addOutlineEntry(e.xpath('main/h1')[0].text_content(),'p'+str(k),0,False)
    c.setStrokeColor(colors.HexColor(teal));c.setLineWidth(2.4);c.line(left,H-29,W-left,H-29)
    label(left,H-47,e.xpath('header/span')[0].text_content().replace('　',' '),8.1,teal,True)
    label(W-left,H-47,'24.12.2026',8.2,muted,False,'end')
    y=make(e,k,size,True);print(k,round(size,1),round(y));assert y>47
    c.setStrokeColor(colors.HexColor(light));c.setLineWidth(.55);c.line(left,42,W-left,42)
    label(left,26,'КАББАЛА    /    R130    /    M1',8,muted,True)
    label(W-left,26,f'{k:02d}   /   18',8,muted,True,'end')
    c.showPage()
c.save()
