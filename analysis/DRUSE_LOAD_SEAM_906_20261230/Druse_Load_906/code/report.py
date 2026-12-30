"""Build the self-contained viewer from the five MD trajectories."""
from pathlib import Path
import json,base64,csv,html
import numpy as np
root=Path(__file__).resolve().parents[1]
def read(p):return json.loads((root/p).read_text())
def rows(p):
    with (root/'tables'/(p+'.csv')).open()as f:return list(csv.DictReader(f))
def table(headers,rr):
    def tr(row,k):
        return '<tr>'+''.join(f'<{k}>{html.escape(str(c))}</{k}>'for c in row)+'</tr>'
    return '<div class="t"><table><thead>'+tr(headers.split('|'),'th')+'</thead><tbody>'+''.join(tr(row,'td')for row in rr)+'</tbody></table></div>'
def f(x,n=2):return f'{float(x):.{n}f}'.replace('.',',').replace('-','−')
def pct(x):return f(float(x)*100)+'%'
def b64(x):return base64.b64encode(x.tobytes()).decode()
def packet(t):
    x=np.load(root/'frames'/(t+'.npz'))['x'].astype(float)
    x-=x.mean(1,keepdims=True)
    e=np.array([1.,.2,.1])/np.sqrt(1.05); y=np.array([-.2,1.,0.])/np.sqrt(1.04)
    x=x@np.stack([e,y,np.cross(e,y)],axis=1)
    p=np.rint(x*1000)
    assert abs(p).max()<32767 and x.shape[0]==161
    v=dict(n=len(x[0]),xyz=b64(p.astype('<i2')),side=b64((x[0,:,0]>0).astype('u1')))
    with np.load(root/('alternative'if t.endswith('075')else 'cases')/(t+'.npz'))as z:
        for k in ('P_norm','gap','S','big','second'):v[k]=z[k].tolist()
        assert min(z['P_norm'])>=-.2 and max(z['gap'])<=50
    return v
tags=['3m011_p_090','01_p_090','04_p_090','06_p_075','06_p_090']
order=tags[3:]+tags[:3]
a={r['code']:r for r in rows('cases')+rows('pure')}
names=dict(zip(tags,['3m011','01','04','06 · 0,75','06 · 0,90']))
flow={s['tag']:s for path in (root/'flux').rglob('summary.json')for s in json.loads(path.read_text())}
contacts={r['tag']:r for r in rows('contacts')}
def pieces(r):return r['big']+(' + '+r['second']if int(r['second'])else '')
def orient(r):return r['orient']+' → '+r['end_orient']
def label(r):return 'целое' if int(r['intact']) else 'раскол' if int(r['split'])else 'прочее'
data={}
data['DETAIL']=table('Тело|Атомов|Конец|Ориентации|Остаток импульса|Контакты',
    [[names[t],r['n'],pieces(r),orient(r),pct(r['late']),pct(r['S'])]for t in order for r in [a[t]]])
data['FLUX']=table('Тело|P₀|∫F dt|P(9,6)|Новых пар|Их вклад в ∫F dt',
    [[names[t],f(s['P_rel0']),f(s['J']),f(s['P_rel96']),c['later'],f(c['J_new'])]for t in order for s,c in [(flow[t],contacts[t])]])
data['ENERGY']=table('Тело|ΔKᵣ|ΔK∥|ΔK⊥|ΔU|ΔK⊥ без удара',
    [[names[t],f(float(r['Kend'])-float(r['K0']),4)]+[f(r[k],4) for k in ('otherlong_gain','transverse_gain','potential_gain')]+[f(a[r['key']+'_p_000']['transverse_gain'],4)]for t in order for r in [a[t]]])
def group(r):return [r[k] for k in ('total','intact','split','mechanical','druse_both')]
groups=[[name]+group(r)for name,r in zip(['Облако · +v · 0,90','Облако · −v · 0,90','Облако · +v · A = 2,15','Выдержка 0,32 · +v · 0,90','G4 · +v · 0,90'],rows('groups'))]
extra=rows('alternative');lower=[r for r in extra if r['direction']=='same']
groups.append(['Облако · +v · 0,75',len(lower)]+[sum(int(r[k])for r in lower)for k in ('intact','split','mechanical','druse_both')])
data['GROUPS']=table('Серия|Всего|Целы|Раскол|Мех. тест|Друза',groups)
data['OBS']='В основной серии без затравки целыми остались 7 из 48 тел при двух знаках скоростей. По механическому тесту прошли 5, из них сборка 07 прошла при обоих знаках. Две ориентации перед первым ударом имела только 06. Она раскололась при 0,90 в обоих случаях. В дополнительной серии при 0,75 прошли все 24 тела, включая 06. Уменьшение нагрузки здесь проверялось после получения основных результатов.</p><p>В G4 у 15 из 16 тел было по меньшей мере две ориентации до удара. Из этих 15 целыми остались 11, а 7 прошли механический тест и сохранили несколько ориентаций. У 3m001 и 3m101 по 1 659 атомов и по две начальные ориентации. Первая прошла тест, вторая разделилась на 855 и 804 атома. В G4 входят два образца, использованные при выборе дозы. Отдельно при прежней амплитуде A = 2,15 раскололись и 3m011, и 3m111.'
pa=[(a[r['code']],r) for r in extra if r['direction']=='perp']
assert len(pa)==7 and all(int(x['split'])and int(y['intact'])and x['n']==y['n'] for x,y in pa)
data['REPEAT']='Каждое из семи уцелевших тел после охлаждения испытано дважды из одного состояния. По прежней оси раскололись <b>7 из 7</b>. По перпендикулярной оси все семь остались целыми, четыре прошли механический тест, три из этих четырёх имели несколько ориентаций до и после второго удара. В обоих направлениях внесено 0,90 ε на атом. Поперечный опыт добавлен после получения продольных результатов. Он показывает зависимость от оси в приготовленных телах. Отделить влияние первого удара от исходной формы и охлаждения по этим парам нельзя.'
data['AGAIN']=table('Старт|Атомов|Вдоль|Поперёк|Тест поперёк|Ориентации поперёк',
    [[x['key'][1:],x['n'],pieces(x),pieces(y),'да'if int(y['mechanical'])else 'нет',orient(y)]for x,y in pa])
cs=[]
for k in ('06','3m011','01','04'):
    for tag,mode in [('p_000','без удара'),('p_075','0,75'),('p_h075','0,75 · Δt/2'),('p_090','0,90'),('m_090','0,90 · −v'),('p_h090','0,90 · Δt/2'),('p_q090','0,90 · Δt/4'),('p_a142','А = 1,42'),('p_a215','А = 2,15')]:
        r=a.get(k+'_'+tag)
        if r:cs.append([k,mode,f(r['dose'],3),label(r),pieces(r),orient(r),pct(r['late'])if r['late']else '—'])
data['CONTROL']=table('Тело|Опыт|ΔK/N|Исход|Конец|Ориентации|Остаток',cs)
back=[]
for t in order:
    s=read('inverse/'+t+'/summary.json');z=read('inverse/'+t+'/free_summary.json')
    assert s['checks']==437 and s['impulse_matches']==160 and s['body_matched']
    back.append([names[t],s['checks'],f(s['first_over_0p1']['hit/negate']),f(z['rms_x']),pct(z['final']['S']),z['final']['big']])
data['BACK']=table('Тело|Сверено|−v, время|Ошибка, σ|Контакты|Атомов вместе',back)
data['BACKWORD']='У 06 после удара 0,90 два осколка соединились при простом обращении скоростей к обратному времени 34,32. К концу вместе были 1 669 атомов и сохранилось 61,63% исходных соседних пар. С журналом совпали все 2 185 контрольных срезов и все 800 приращений импульса. При простом обращении скоростей два осколка 04 вновь оказались вместе к обратному времени 33,12. В конце вернулось 55,60% исходных соседних пар. У 3m011 число поверхностных ориентаций прошло последовательность 3 → 2 → 4. Возврат связности и возврат микросостояния различимы.'
data['DATA']=json.dumps([packet(t) for t in tags],separators=(',',':'),allow_nan=False)
out=(root/'code/report.in').read_text()
for k,v in data.items():out=out.replace('@@'+k+'@@',v)
assert '@@' not in out
(root/'Druse_Load_906.html').write_text(out)
