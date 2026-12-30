"""Create the self-contained Russian viewer from the tables and coordinates."""
import base64,csv,json,sys,html
import numpy as np
from measure import ROOT,out,components
read=lambda p: json.loads(p.read_text())
fmt=lambda a,n=2: f'{float(a):.{n}f}'.replace('.',',')
pc=lambda a: fmt(float(a)*100)
pct=lambda a:pc(a)+'%'
def grid(names,rows,em=1):
    s='<div class="twrap"><table><thead><tr>'+''.join('<th>'+c+'</th>'for c in names)+'</tr></thead><tbody>'
    for fields in rows:
        s+='<tr>'+''.join(('<td class="em">' if j==em else '<td>')+str(x)+'</td>' for j,x in enumerate(fields))+'</tr>'
    return s+'</tbody></table></div>'
def c64(z):return base64.b64encode(z.tobytes()).decode()
def frame(y):
    p=np.rint((y-y.mean(0))*1000)
    assert abs(p).max()<32767
    return c64(p.astype('<i2'))
def make():
    z=read(out/'summary.json');audit=read(ROOT/'audit.json')
    rs=[read(ROOT/'reverse'/root/'summary.json') for root in ['0p','0m']]
    def avg(mode='main',group='all'):return [r for r in z['means'] if r['mode']==mode and r['group']==group]
    def select(k,mode='main',group='all'):return [r[k]for r in avg(mode,group)]
    main=avg()
    signs=[r for r in z['signs'] if r['mode']=='main']
    paths=[r for r in z['paths'] if r['mode']=='main']
    n=sum(r['n']for r in signs); up=sum(r['S_up']for r in signs)
    npath=len(paths);nr=sum(r['rising'] for r in paths)
    table=dict(STEPS=f'{up} из {n}',UP=f'{nr} из {npath}',NLEAF=str(npath))
    assert all(a['n40']==2 for a in z['main'])
    assert len(paths)==64 and n==112 and len(z['main'])==120
    assert all(r['checks']==992 for r in rs)
    for i,r in enumerate(main):
        for metric in ['S','L','C','S130','S140']:
            assert abs(r[metric]-audit['generations'][str(i+1)]['mean'][metric])<1e-12
    table['LEDE']='С каждым поколением друза прочнее не становилась. В четырёх поколениях доля соседних пар, сохранившихся после одного и того же удара, составила <strong>'+' → '.join(map(pct,select('S')))+'.</strong>'
    table['PRIMARY']=grid(['Удар','Тел','S, +','S, −','Среднее S','Разброс S'],[(f'G{i+1}',r['count'],pct(select('S',group='p')[i]),pct(select('S',group='m')[i]),pct(r['S']),pc(r['Smin'])+'–'+pct(r['Smax'])) for i,r in enumerate(main)],4)
    table['STATS']=grid(['Переход','Выше','Ниже','Равно','ΔS в среднем'],[(f'G{i+1} → G{i+2}',q['S_up'],q['n']-q['S_up']-q['ties'],q['ties'],fmt(100*(main[i+1]['S']-main[i]['S']))+' п. п.') for i,q in enumerate(signs)])
    s0=next(r for r in paths if r['tag']=='0m000')
    table['STORY']='На заранее выбранном для обращения пути 0m000 доля контактов менялась так — '+' → '.join(pct(s0['S'+str(i)]) for i in range(1,5))+'. Из всех путей '+str(sum(t['net']>0 for t in paths))+' закончились выше своего исходного уровня. Потомки с общим предком зависят друг от друга. Число путей не равно числу независимых экспериментов.'
    table['LOSS']=grid(['Удар','Разошлись','Внутри','Порядок до','После','Тот же тип'],[(f'G{i+1}',*[pct(r[k])for k in ('separated','broken_inside','order','order_after','same_type')])for i,r in enumerate(main)],2)
    robust=list(csv.DictReader((out/'robust_paths.csv').open()))
    stable=[r for r in robust if r['S']=='+++']
    assert len(stable)==nr
    equal=sum(q['same']=='+++' for q in stable)
    radius=sum(q['S130']==q['S140']=='+++'for q in stable)
    assert (nr,equal,radius)==(3,3,1)
    table['STORY']+=f' При одинаковой энергии удара на атом все три пути сохранили рост S. Когда радиус контакта изменяли до 1,30σ и 1,40σ, рост сохранялся только на одном пути.'
    table['LOSSWORD']='@@LOSSWORD2@@'
    table['PROBES']=grid(['Режим','G1','G2','G3','G4'],[
        ['Основной',*map(pct,select('S'))],
        ['1,90 вдоль',*map(pct,select('S','same'))],
        ['0,65 поперёк',*map(pct,select('S','cross'))],
        ['Без удара',*map(pct,select('S','zero'))],
        ['ΔK/N, основной',*[fmt(a,3) for a in select('dose')]]],-1)
    table['PROSE']='@@PROSE2@@'
    table['RADII']=grid(['Показатель','G1','G2','G3','G4'],[[title,*map(pct,select(k))] for title,k in [('S при 1,30σ','S130'),('S при 1,40σ','S140'),('L','L'),('C','C'),('S по массе¹','S_mass')]]+[['Атомов до',*[fmt(v,1) for v in select('n')]]],-1)
    with open(out/'probes.csv')as f:probes=list(csv.DictReader(f))
    zmain={a['tag']:a['S']for a in z['main']}
    diff=lambda mode:max(abs(float(a['S'])-zmain[a['tag']])for a in probes if a['mode']==mode)
    table['DT']='¹ Вес дочери равен весу родителя, умноженному на долю его массы в осколке. В каждом поколении веса нормированы заново. Для восьми тел на путях 0p000 и 0m000 повторено по два удара с шагами 0,002 и 0,001. Наибольшее отличие S от шага 0,004 составило '+fmt(100*diff('half'))+' и '+fmt(100*diff('quarter'))+' п. п. соответственно. Уточнялся только удар, во всех случаях из того же входного состояния.'
    paired=list(csv.DictReader((out/'paired_means.csv').open()))
    assert sum(int(r['n'])for r in paired)==120
    table['BASE']='Дополнительный анализ после первых данных. Из соседних пар берём только те, которые сохранились в парном опыте без удара. Из них основной удар пережили '+' → '.join(pct(r['survival_if_stable']) for r in paired)+'.'
    def timeof(result,mode):
        r=result['stop_time_or_end']['grow3_from_end/'+mode]
        assert r['rms_x']>.1
        return fmt(r['elapsed'])
    table['RETURN']=grid(['Цепь','Только −v','С теплом','С журналом'],[(tag,timeof(r,'negate'),timeof(r,'undo_heat'),f'{r["checks"]} / 992')for tag,r in zip(['0p000','0m000'],rs)],3)
    table['REV']='Два средних столбца показывают время от последнего разлома до первой проверки с позиционной RMS выше 0,1σ без численных поправок. Обратная нагрузка и присоединение боковых частиц учтены в обеих колонках. Последний столбец показывает число совпавших контрольных сумм координат и скоростей при полном обращении. По каждому пути выполнено '+f'{rs[0]["steps_each_way"]:,}'.replace(',',' ')+' шагов в каждом направлении. Поправки блоков для двух цепей содержат '+f'{sum(r["dynamics_nz"] for r in rs):,}'.replace(',',' ')+' ненулевых компонент.'
    table['LIMIT']='Для четырёх исходных тел проверены оба знака начальных скоростей. В каждом из 120 основных ударов образовалось ровно два осколка от 40 атомов. У 56 родителей первых трёх уровней оба осколка продолжили рост. Вывод относится к выбранному профилю импульса, временному окну и способу охлаждения. Эта нагрузка почти делит тело пополам. Порог прочности и вероятность выдержать произвольный удар не измерялись.'
    at=sum(r['n']for r in z['main'] if r['g']<4);tiny=sum(r['debris']for r in z['main'] if r['g']<4)
    table['QC']='На первых трёх уровнях в обломки меньше 40 атомов попало '+str(tiny)+' из '+str(at)+' атомов при суммировании по ударам ('+pct(tiny/at)+'). Их учитывали при измерении последствий каждого удара. Самый крупный из неиспользованных обломков во всей основной серии имел 27 атомов. Независимая проверка пересчитала компоненты, контакты и балансы по конечным координатам. Максимальный модуль изменения полной энергии на атом в свободном участке после основного импульса составил '+format(audit['max_abs']['delta_E_per_atom'],'.3g').replace('.',',')+' ε. При росте энергия отводится внешним термостатом.'
    chart={sg:[{k:q[k]for k in ['S','L','C']}for q in avg('main',sg)] for sg in ['all','p','m']}
    nodes={}
    for row in z['main']:
        tag=row['tag']
        with np.load(ROOT/'data'/tag/'run.npz') as raw:
            x=raw['x'];b=raw['bx']
        labels,sizes=components(b);ranks=np.argsort(-np.bincount(labels),kind='stable')
        colors=np.full(len(x),2,dtype=np.uint8)
        for rank in [0,1]:colors[labels==ranks[rank]]=rank
        nodes[tag]=dict(pre=frame(x),post=frame(b),colors=c64(colors),**{k:row[k]for k in ['n','top','second','debris','pairs','retained','S','L']})
    table['FRONT']=json.dumps(dict(chart=chart,nodes=nodes,paths=sorted([r['tag']for r in paths])),separators=(',',':'))
    from copy_report import words
    table.update(words)
    page=(ROOT/'code'/'page.in').read_text()
    for k,v in table.items():page=page.replace('@@'+k+'@@',v)
    assert '@@' not in page
    (ROOT/'Druse_Cycles_906.html').write_text(page)
if __name__=='__main__':make()
