"""Make the stand-alone Russian report from the verified result tables."""
import json,csv,sys,re,math
from pathlib import Path
root=Path(__file__).resolve().parents[1]
o=Path(sys.argv[1]); dest=Path(sys.argv[2]);s=(root/'src/template.html').read_text()
def field(k,t):
    global s
    assert '@@'+k+'@@' in s,k
    s=s.replace('@@'+k+'@@',str(t))
def read(f):return list(csv.DictReader(f.open()))
def num(v,n=4,sign=False):
    x=float(v)
    if abs(x)<.5*10**(-n):x=0.
    return f"{x:{'+' if sign and x!=0 else ''}.{n}f}".replace('.',',').replace('-','−')
def sci(v):
    if v==0:return '0'
    a,b=f'{v:.2e}'.split('e')
    return num(a,2)+' × 10<sup>'+str(int(b)).replace('-','−')+'</sup>'
def table(head,rows):
    def row(t,vs):return '<tr>'+''.join('<'+t+'>'+str(v)+'</'+t+'>' for v in vs)+'</tr>'
    return '<div class="tab"><table><thead>'+row('th',head)+'</thead><tbody>'+''.join(row('td',r) for r in rows)+'</tbody></table></div>'
modes=['noee','lowee'];names=['Фон','A','B']
labs=['Без SimAll','С SimAll']
fits=read(o/'summary/fits.csv');direct=read(o/'direct.csv')
steps=read(o/'summary/steps.csv');dg=read(o/'summary/diagnostics.csv')
groups=[[q for q in fits if q['mode']==m] for m in modes]
assert all([q['case'] for q in g]==['control_control','pulse_A','pulse_B'] for g in groups)
cross=[];bars=[];codes=[];differences=[]
for i,g in enumerate(groups):
    a,b=[float(d['delta_sum']) for d in g[1:]]
    cross.append([labs[i],num(a,3),num(b,3),num(b-a,3)])
    for name,d in zip(names[1:],g[1:]):
        differences.append([name+' · '+['без','с'][i],num(d['delta_prior']),num(d['delta_sum']),num(d['change_delta'],4,True)])
    head=['Параметр',*names]
    def tab(keys):
        return table(head,[[label,*[num(d[k],digits) for d in g]] for label,k,digits in keys])
    pars=tab([('ω<sub>b</sub>','omega_b',7),('ω<sub>cdm</sub>','omega_c',7),('H₀','H0',4),('n<sub>s</sub>','n_s',6),('ln(10¹⁰ A<sub>s</sub>)','ln_1e10_As',6),('τ','tau',6),('Калибровка ACT','yp2',6),('Y<sub>p</sub> BBN','Yp',7),('N<sub>eff</sub>','Neff',6),('r<sub>d</sub>, Мпк','rd_Mpc',4)])
    comps=tab([('Planck','Planck',4),('ACT DR4','ACT',4),('DESI Lyα','DESI',4),('SimAll','lowE',4),('χ² всего','sum',4),('Δχ²','delta_sum',4)])
    inv=[('Planck','delta_Planck'),('ACT DR4','delta_ACT'),('DESI Lyα','delta_DESI'),('SimAll','delta_lowE')]
    diff=table(['К фону','A','B','B − A'],[[label,num(g[1][k],4,True),num(g[2][k],4,True),num(float(g[2][k])-float(g[1][k]),4,True)] for label,k in inv+[('Всего','delta_sum')]])
    iter_values=tab([('χ² на старте','initial',4),('Основной поиск','primary',4),('Шаг из #266','secondary_trial',4),('Лучший новый','sum',4),('Выигрыш','gain',4)])
    tags={'primary':'основной поиск','secondary':'шаг из #266','polish':'уточнение','stencil':'стартовая сетка'}
    sources=', '.join(name+' — '+tags[r['source'].split('_')[0]] for name,r in zip(names,g))
    stepnote=(' <p class="note">При ступенчатом чтении SimAll в тех же новых точках Δχ² для A и B равны '+num(g[1]['delta_simall_step_total'])+' и '+num(g[2]['delta_simall_step_total'])+'. Отдельного поиска по ступенчатой функции нет.</p>') if i else ''
    codes.append(f'<article id="m{i}"><h3>{labs[i]}</h3>'+pars+'<p class="note">H₀ дан в км/с/Мпк. Значения Y<sub>p</sub> и N<sub>eff</sub> следуют из входов BBN. Эффективность поляризации ACT оптимизирована отдельно.</p><h4>Из чего складывается Δχ²</h4>'+diff+stepnote+'<details><summary>Абсолютные вклады и ход поиска</summary>'+comps+iter_values+'<p>'+sources+'.</p></details></article>')
    for j,x in enumerate([a,b]):
        bars.append(f'<div class="bar"><b>{names[j+1]} · '+('с' if i else 'без')+'</b><div class="track"><span class="series'+str(j)+'" style="width:'+str(100*x/14)+'%"></span></div><strong>'+num(x,3)+'</strong></div>')
field('MAIN',table(['Данные','A','B','B − A'],cross));field('BARS',''.join(bars))
field('PANELS',''.join(codes));field('DIFF',table(['SimAll','Прежнее','Новое','Сдвиг'],differences))
eff=read(o/'summary/effect.csv')
field('TAU',table(['τ','Без','С','Изменение'],[[name,num(a['tau'],5),num(b['tau'],5),num(float(b['tau'])-float(a['tau']),5,True)] for name,a,b in zip(names,*groups)]))
field('COST',table(['Прибавка к Δχ²','A','B'],[[label,*[num(d[k],4,True) for d in eff[1:]]] for k,label in [('delta_lowE_at_noee','До подгонки'),('relative_refit_change','Вклад подгонки'),('delta_delta','После подгонки')]]))
field('COUNT',len(direct));field('TRIALS',len(steps));field('ACCEPT',sum(int(a['accept']) for a in steps))
field('MAXERR',sci(max(float(r['max_abs_chi2_error']) for r in direct)))
field('MAXBIN',sci(max(float(r['max_abs_bin_error']) for r in direct)))
field('MAXSHIFT',num(max(abs(float(r['change_delta'])) for r in fits),5))
field('PRIMARYGAP',num(max(float(r['primary_gap']) for r in fits),5))
flag=max(abs(float(r['change_delta'])) for r in fits)<.1
field('DECISION','Все четыре сдвига укладываются в допуск повтора 0,10.' if flag else 'Как минимум один сдвиг выходит за допуск повтора 0,10.')
field('SENS',table(['Проверка','Фон','A','B'],[[labs[i],*[num(r['prediction_from_selected'],4) for r in dg if r['mode']==m and r['branch']=='polish']] for i,m in enumerate(modes)]))
ll=read(o/'direct_bbn.csv')
net=[]
for i,g in enumerate(groups):
    for nm,r in zip(names,g):
        b=next(a for a in ll if a['mode']==r['mode'] and a['case']==r['case'])
        assert r['key']==b['key']
        net.append([nm+(' · с' if i else ' · без'),num(b['Yp_direct'],7),num(1.e5*float(b['D_H_direct']),6),num(1.e8*float(b['Yp_difference']),2,True)])
field('LINX',table(['SimAll','Y<sub>p</sub>','10⁵ D/H','10⁸ δY<sub>p</sub>'],net))
field('YMAX',sci(max(abs(float(b['Yp_difference'])) for b in ll[1:])))
tt=read(o/'followup/test.csv')
field('CTRL',table(['Точка','Прогноз','Факт'],[[r['case'][-1]+(' · с SimAll' if r['mode']=='lowee' else ' · без SimAll'),num(r['predicted_gain'],5,True),num(r['actual_gain'],5,True)] for r in tt]))
assert '@@' not in s
dest.write_text(s)
