from pathlib import Path
import csv,json,sys,re,html
P=Path(__file__).resolve().parents[1];R=P/'runs';B=P/'bbn/results'
s=Path(__file__).with_name('report.html').read_text()
def put(t,v):
    global s
    assert '@@'+t+'@@' in s
    s=s.replace('@@'+t+'@@',v)
def read(p):return list(csv.DictReader(p.open()))
def ind(p):return {q['case']:q for q in read(p)}
def num(x,k=5):
    return format(float(x),'.'+str(k)+'f').replace('.',',').replace('-','−')
def sci(x):
    if float(x)==0:return '0'
    mant,exponent=format(float(x),'.3e').split('e')
    return num(mant,3)+' × 10<sup>'+str(int(exponent)).replace('-','−')+'</sup>'
def table(t,headers,rows):
    def tr(tag,vals):return '<tr>'+''.join('<'+tag+'>'+v+'</'+tag+'>' for v in vals)+'</tr>'
    put(t,'<div class="t"><table><thead>'+tr('th',headers)+'</thead><tbody>'+''.join(tr('td',row) for row in rows)+'</tbody></table></div>')
scan=read(R/'scan/temperature.csv')
xy=[[float(row[n]) for n in ['T_keV','delta_Neff_A','delta_Neff_B','A_half','B_half','F_A_crit','F_B_crit']] for row in scan]
put('DATA',json.dumps(xy))
table('TEMP',['T, кэВ','ΔN A','ΔN B','F* A','F* B'],[[num(t,1),num(a),num(b),num(c),num(d)] for t,a,b,_,_,c,d in xy])
res=ind(B/'results.csv')
cases=['control_control','pulse_A','pulse_B'];labs=['Фон','A','B']
table('BBN',['Вариант','N<sub>eff</sub>','Y<sub>p</sub>','10⁵ D/H'],[[lab+' · '+name,num(res[c]['N_eff'],6),num(res[c][algo+'_Yp'],7),num(1e5*float(res[c][algo+'_D_H']),6)] for name,algo in [('LINX','LINX'),('PRIMAT','PRIMAT_native')] for c,lab in zip(cases,labs)])
def delta(case,metric,scale=1):
    return scale*(float(pr[case+'_B'][metric])-float(pr[case+'_A'][metric]))
pr={r['case']:r for r in read(P/'primat/archived/values.csv') if r['rate_grid_npts']=='1000'}
table('SOURCE',['PRIMAT','δ N<sub>eff</sub>','δ Y<sub>p</sub>','δ (10⁵ D/H)'],[[label,num(delta(case,'Neff'),7),num(delta(case,'YPBBN'),8),num(delta(case,'DoH',1e5),7)] for label,case in [('Внешний','pulse'),('Вещество','dust'),('Излучение','radiation')]])
table('GEOM',['Вариант','F','N<sub>eff</sub>','H₀','r<sub>d</sub>'],[[q['case'] if float(q['F']) else 'Фон',num(q['F'],2),num(q['N_eff'],5),num(q['H0'],4),num(q['rd_Mpc'],4)] for q in read(R/'response/geometry.csv')])
stats=read(R/'likelihood/likelihood.csv')
sums=json.loads((R/'likelihood/summary.json').read_text())
assert sums['complete'] and sums['pass_projection'] and sums['pass_replay']
put('CHI',sci(sums['max_abs_chi2_error']));put('DIRECT',sci(sums['max_abs_direct_error']));put('GAIN',sci(max(float(t['gain']) for t in read(R/'likelihood/conditional.csv'))))
put('HE',sci(max(float(x['abs_delta']) for x in read(P/'comparison.csv') if x['kind']=='direct_BBN')))
rows=[]
for label,d in [('Задан H₀','fixed'),('Задан θₛ','angle')]:
    u=ind(R/('fixed_stats/joint_'+d+'.csv'))
    a,b=[float(u[c]['delta_chi2_CMB_Lya']) for c in cases[1:]]
    rows.append([label,num(a,3),num(b,3),num(b-a,3)])
points=[];profile=read(P/'inputs/cmb_sixfit/results/profile_minima.csv')
for mode in ('noee','lowee'):
    for grid in ('archive','fine'):
        u={x['case']:x for x in stats if x['mode']==mode and x['grid']==grid}
        a,b=[float(u[c]['delta_chi2']) for c in cases[1:]]
        label=('С EE' if mode=='lowee' else 'Без EE')+' · '+('исх.' if grid=='archive' else 'точн.')
        rows.append([label.replace('EE','lowE'),num(a,4),num(b,4),num(b-a,4)])
        for c,lab in zip(cases,labs):
            p=next(q for q in profile if q['CLASS_grid']==grid and ('SimAll' in q['data'])==(mode=='lowee') and q['case']==c)
            points.append([lab+' · '+label.replace('EE','lowE'),num(p['H0'],4),num(p['omega_b'],7),*[num(u[c][k],4) for k in ['Planck','ACT','DESI','lowE','sum']]])
table('CMB',['Условия','Δχ² A','Δχ² B','B − A'],rows)
table('POINTS',['Точка','H₀','ω<sub>b</sub>','Planck','ACT','Lyα','lowE','χ²'],points)
u=read(R/'amplitudes/amplitudes.csv')
mr=[]
for key,lab in [('half','½ и ½'),('unit','1 и 1'),('equal','1 и 0,95')]:
    a,b=[float(q['delta_chi2_CMB_Lya']) for q in u if q['test']==key and q['case']!='control_control']
    mr.append([lab,num(a,4),num(b,4),num(b-a,4)])
table('AMPS',['F у A и B','Δχ² A','Δχ² B','B − A'],mr)
eq=json.loads((R/'amplitudes/equal.json').read_text())
assert eq['shape'][0]==8199 and max(eq['max_abs_by_col'])==0 and eq['delta_chi2_BA']==0
grids=read(R/'grid/compare.csv')
table('GRID',['Сетка','Δχ² A','Δχ² B','B − A'],[[L,num(a,4),num(b,4),num(b-a,4)] for L,I in [('Исходная','archive'),('Уточнённая','fine'),('Более частая','finer')] for a,b in [[float(x['delta_chi2']) for x in grids if x['grid']==I and x['case']!='control_control']]])
assert '@@' not in s
Path(sys.argv[1]).write_text(s)
