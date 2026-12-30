from grid import *
from color import local,conj
def vec(r):return np.array([float(r[k])for k in ('D','Y','Li')])
def analyze():
    a=e.read('out/runs.csv')
    rows=e.read('out/terms.csv')
    info=json.load(open('out/grid.json'))
    vals={(r['case'],r['word'],int(r['sign']),int(r['q']),r['table'],r['type'],r['label']):vec(r) for r in rows}
    def data(r):return np.array([float(r[k])for k in ('D5','Yp','Li10')])
    raw={(r['case'],r['word'],int(r['sign']),int(r['q']),r['table'],int(r['mask'])):data(r)for r in a}
    assert len(vals)==len(rows) and len(raw)==len(a)
    assert all(dict(local(i,'solo',d))=={j:conj(z)for j,z in local(i,'minus',d)} for i in range(16) for d in signs)
    assert all(small[m,s,'solo',j]==p for (m,s,l,j),p in small.items() if l=='minus')
    flag=[]
    for w,s,i in product('AB',signs,range(24)):
        flag.append([w,s,i,motif(w,i),E[w,s,i],E[w,s,(i+s)%24],*[str(prob(w,i,s,v,mode,24)) for mode,v in [('main',1),('main',2),('main',3),('dephase',3),('plus',3)]]])
    e.write('switches','word sign cut letters E E_next pV pQ pVQ p_dephased p_plus',flag)
    L=[];P=[];R=[]
    for w,s in product('AB',signs):
        for r in rows:
            if (r['case'],r['word'],int(r['sign']),int(r['q']),r['table'])!=('main',w,s,3200,'L'):continue
            tp,l=r['type'],r['label']
            def v(q,tab):return vals['main',w,s,q,tab,tp,l]
            R.append([w,s,tp,l,*v(3200,'L'),*(v(3200,'R')-v(3200,'L'))])
            for tab in 'LR':
                L.append([w,s,tab,tp,l,*(v(1600,tab)-v(800,tab)),*(v(3200,tab)-v(1600,tab))])
        def h(c,m=15,q=1600,t='L'):return raw[c,w,s,q,t,m]
        for case in sorted(set(r['case']for r in rows)-{'empty'}):
            P.append([w,s,case,*(np.log(h(case)/h(case,12))*1e6),*(np.log(h('main')/h(case))*1e6)])
    e.write('precision','word sign table type label med_low_D med_low_Y med_low_Li high_med_D high_med_Y high_med_Li',L)
    e.write('alt','word sign case color_D color_Y color_Li main_minus_alt_D main_minus_alt_Y main_minus_alt_Li',P)
    e.write('table','word sign type label L_D L_Y L_Li RmL_D RmL_Y RmL_Li',R)
    info['terms_high_medium_ppm']=np.max(abs(np.array([r[-3:]for r in L])),axis=0).tolist()
    info['terms_medium_low_ppm']=np.max(abs(np.array([r[-6:-3]for r in L])),axis=0).tolist()
    info['max_table_delta_total_ppm']=np.max(abs(np.array([r[-3:]for r in R if r[3]=='total'])),axis=0).tolist()
    info['zero_source_max_ppm']=float(max(np.max(abs(vec(r)))for r in rows if r['case']=='empty'))
    for k in ('mass_error','energy_jump','shooting_error'):info[k]=max(float(r[k])for r in a)
    info['obs_distance_max']=max(float(r['MH']) for r in e.read('out/distance.csv'))
    info['fit_F_max']=max(float(r['F'])for r in e.read('out/profiles.csv') if r['mask']=='15')
    info['T_event_minmax']=[f(float(r['T_keV'])for r in e.read('out/events.csv')if r['case']=='main'and r['mask']=='15') for f in (min,max)]
    assert info['mass_error']<1e-8 and info['zero_source_max_ppm']<.01 and info['energy_jump']<1.e-10
    assert max(info['terms_high_medium_ppm'])<.5
    info['probe_degeneracy_all_tagged']=True
    print(info)
    Path('out/check.json').write_text(json.dumps(info,indent=1)+'\n')
if __name__=='__main__':analyze()
