from verify import *
import json
def picture(r):
    out=['<svg role="img" aria-label="Пять слоёв, 19 атомов" viewBox="0 0 640 180" xmlns="http://www.w3.org/2000/svg">']
    for z in range(-2,3):
        x=64+128*(z+2)
        out.append(f'<rect x="{x-62}" y="1" width="124" height="175" fill="{("#e3eef3" if not z else "#f6f5f0")}"/>')
        label='CBABC'[z+2]
        out.append(f'<text x="{x}" y="28" fill="#254560" font-size="22" text-anchor="middle">{label}</text>')
        pts=[a for a in r['atoms'] if a[1]==z]
        old=sum(p[0]<50000 for p in pts)
        out.append(f'<text x="{x}" y="164" fill="#254560" font-size="20" text-anchor="middle">{old}/{len(pts)}</text>')
        for i,_,u,v,_ in pts:
            out.append(f'<g transform="translate({x+38*u:.2f},{88-38*v:.2f})"><title>№ {i}, поколение G{i//10000}</title>')
            if i==r['center']:out.append('<circle r="16" fill="white" stroke="#122a45" stroke-width="2"/>')
            out.append('<circle r="10" fill="#163650"/>' if i<50000 else '<path d="M0 -12 L12 0 L0 12 L-12 0Z" fill="#ce7114" stroke="#954d06"/>')
            out.append('</g>')
    return ''.join(out)+'</svg>'
def grid(h,rows,caption):
    cells=lambda row,el:'<tr>'+''.join(f'<{el}>{c}</{el}>' for c in row)+'</tr>'
    return '<figure><table><thead>'+cells(h,'th')+'</thead><tbody>'+''.join(cells(r,'td') for r in rows)+'</tbody></table><figcaption>'+caption+'</figcaption></figure>'
def decay():
    t=table('cavity/out/validation')+table('cavity/out/fatigue')
    out=[]
    for i in range(1,16,2):
        u=[r for r in t if int(r['g'])==i]
        h=[r for r in u if r['j'] in ('0','3')]
        f=[r for r in u if r['j'] in ('1','2')]
        out.append([i,len(u),*sums(u,'blind','correct','both'),sum(int(r['hitD']) for r in h),sum(int(r['hitD']) for r in f)])
    print('fatigue',out)
    return grid(['Этап','Дошли','A','C','Оба знака','D из 32','D в контроле'],out,'A, C и два знака считаются из 64. Два последних столбца показывают D на 32 исходных двойниках и на 32 контрольных входах. Проверяется только конечный срез каждого этапа.')
modes={'whole':'Без выемки','target':'112 опор','remote':'112 вдали','min':'Три опоры','mincontrol':'Три вдали','plus':'Сдвиг +3','minus':'Сдвиг −3'}
def cuts():
    t=table('ablate/out/compare')
    k={(r['mode'],r['sg'],r['dt'],r['anchor']):r for r in t if r['t']=='66'}
    def seq(m,a):return [k[m,s,d,a] for s in ('1','-1') for d in ('0.004','0.002')]
    rows=[]
    for m,label in modes.items():
        w=seq(m,'common')
        rows.append([label]+[r['like'] for r in w]+sums(w,'young','all19'))
        for a in ['common','survivors']:
            v=seq(m,a)
            print(m,a,[(r['like'],r['orient'],r['full'],round(float(r['rms']),2))for r in v])
    return grid(['Удалено','+<br>0,004','+<br>0,002','−<br>0,004','−<br>0,002','Σ новых','Σ все 19'],rows,'Число полных центров CBABC в прежней полосе с прежним расположением слоёв. Общий репер построен по '+w[0]['anchors']+' номерам осколка, сохранившимся во всех семи вариантах. Два последних столбца суммируют четыре расчёта, отдельно для центров новой подачи и для целиком новых окружений.')
def growth():
    out=[]
    for s,label in [('base','79'),('large','156–177')]:
        t=[r for r in table('contact/results/'+s) if r['phase']=='final']
        z=next(r for r in table('contact/results/contrast_'+s) if (r['phase'],r['name'],r['contrast'])==('final','Y','int'))
        out.append([label]+[str(sum(int(r['event']) for r in t if r['j'] in j))+'/'+str(len(t)//2) for j in ['03','12']]+['{:.3f}'.format(float(z['diff'])).replace('.',','),'[…]' if not z else '[{:.3f} … {:.3f}]'.format(float(z['lo']),float(z['hi'])).replace('.',',')])
    return grid(['Атомов у донора','Без поворота или оба','Один поворот','ΔY','95% интервал'],out,'События Y ≥ 3. Контраст ΔY = (Y₀ + Y₃ − Y₁ − Y₂)/2, средний по блокам. Перевыборка согласованных четвёрок внутри каждого фиксированного исходного фрагмента, 20 000 повторов. Интервал не учитывает смену исходных фрагментов.')
def build():
    seq=relay()
    for r in seq:r['svg']=picture(r)
    data=dict(STATIC=seq[0]['svg'],DATA=json.dumps(seq,ensure_ascii=False,separators=(',',':')),FATIGUE=decay(),ABLATE=cuts(),OPEN=growth())
    doc=Path('template.html').read_text()
    for k,v in data.items():doc=doc.replace('@@'+k+'@@',v)
    assert '@@' not in doc
    Path('Druse_Relay_906.html').write_text(doc)
if __name__=='__main__':build()
