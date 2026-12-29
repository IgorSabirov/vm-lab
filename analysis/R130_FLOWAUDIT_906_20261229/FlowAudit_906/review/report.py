from pathlib import Path
import html,csv,sys,math
base=Path(__file__).resolve().parent
def rows(name):return list(csv.DictReader((base/name).open()))
def txt(v):return html.escape(str(v))
def chart():
    series=rows('auditlong/data/windows.csv')
    def x(t):return 70+(math.log2(t)-7)*48
    def y(a):return 235-(a-.25)*680
    q=['<svg viewBox="0 0 650 290" role="img" aria-label="Показатели роста среднего G в обе стороны на удвоениях от 128 до 262144"><g font-size="17" fill="#394965" font-family="system-ui,sans-serif">']
    for v in (0.3,0.35,0.4,0.45,0.5):
        q.append(f'<path d="M66 {y(v)} H614" stroke="#93a3bc" stroke-width="{2 if v==0.5 else 1}"/><text x="60" y="{y(v)+6}" text-anchor="end">{v:.2f}</text>')
    for t in [128,512,2048,8192,32768,131072]:
        q.append(f'<text x="{x(t)}" y="252" text-anchor="middle">{t}</text>')
    q.append('<text x="326" y="283" text-anchor="middle">Конец удвоения времени, такты</text>')
    for sign,c,dash in [('1','#154bb0','none'),('-1','#9c4200','9 5')]:
        pts=[(x(int(r['t'])),y(float(r['alpha_octave'])))for r in series if r['law']=='G' and r['sign']==sign and r['alpha_octave']]
        assert len(pts)==12
        q.append(f'<polyline points="{" ".join(f"{i},{j:.3f}"for i,j in pts)}" fill="none" stroke="{c}" stroke-width="3" stroke-dasharray="{dash}"/>')
        for i,j in pts:
            q.append(f'<circle cx="{i}" cy="{j:.3f}" r="4" fill="{c}"/>' if sign=='1' else f'<path d="M{i} {j-5:.3f} l5 5 -5 5 -5 -5 z" fill="{c}"/>')
    return ''.join(q)+'</g></svg>'
def notes():
    blocks=[]
    for z in (base/'theorems.md').read_text().split('\n\n'):
        if z.startswith('# '):continue
        if z.startswith('## '):
            if blocks:blocks.append('</details>')
            blocks.append('<details><summary>'+txt(z[3:])+'</summary>')
        elif z.startswith('### '):blocks.append('<h3>'+txt(z[4:])+'</h3>')
        elif z.startswith('    '):blocks.append('<div class="eq">'+txt(z.replace('    ','')).replace('\n','<br>')+'</div>')
        elif z.startswith('- '):blocks.append('<ul>'+''.join('<li>'+txt(i[2:])+'</li>'for i in z.splitlines())+'</ul>')
        else:blocks.append('<p>'+txt(z)+'</p>')
    return ''.join(blocks)+'</details>'
def table(labels,data):
    head=''.join('<th>'+txt(a)+'</th>'for a in labels)
    body=''.join('<tr>'+''.join('<td>'+txt(y)+'</td>' for y in r)+'</tr>'for r in data)
    return '<div class="t"><table><thead><tr>'+head+'</tr></thead><tbody>'+body+'</tbody></table></div>'
def num(x,p=3):return f'{float(x):.{p}f}'.replace('.',',')
def windows():
    rr={(r['t'],r['sign']):r for r in rows('auditlong/data/windows.csv') if r['law']=='G'}
    return table(['До t','α +','α −','μ +','μ −'],[[f'{2**i:,}'.replace(',',' ')]+[num(rr[str(2**i),s][k],p)for k,p in [('alpha_octave',4),('mean_L',2)]for s in ('1','-1')]for i in range(7,19)])
def finite():
    return table(['Событий','Медиана','90-й процентиль','Ошибка ≤ 1 %'],[[r['N'],num(100*float(r['median_rel_error']))+' %',num(100*float(r['p90_rel_error']))+' %',r['within_1pct']]for r in rows('result/finite.csv') if r['method']=='interval'])
def orders():
    d={w:{}for w in ('2330','2303','2033')}
    for r in rows('auditorder/result/orders.csv'):
        if r['histogram']=='0233':
            w=r['word'];i=w.index('2');w=w[i:]+w[:i]
            for l in 'SFYVGX':d[w][l+('+'if r['sign']=='1' else '−')]=r[l]
    return table(['Карта',*d],[[l]+[d[w][l] for w in d]for l in ['F+','Y+','V+','X+','S+','G+','X−','S−','G−']])
s=(base/'article.tpl').read_text()
for k,f in [('NOTES',notes),('CHART',chart),('WINDOWS',windows),('FINITE',finite),('ORDERS',orders)]:s=s.replace('[['+k+']]',f())
assert '[[' not in s
out=Path(sys.argv[1]) if len(sys.argv)>1 else base/'ClockAudit_906.html'
out.write_text(s)
