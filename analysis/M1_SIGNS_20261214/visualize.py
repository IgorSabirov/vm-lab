"""Static comparison and offline interactive subset explorer."""
from core import *
import json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
def read(stem):
    d=pd.read_csv(out/(stem+'.csv'),float_precision='round_trip',dtype={'sites':str})
    d['t']=d.t.astype(float)
    return d
q=read('all_subsets');u=read('uniform_subsets');b=read('local_subsets')
z=pd.concat([b,q,u]).drop_duplicates(['pair','t','board','mask'],keep='first')
z=z.sort_values(['pair','t','board','mask'],ascending=[True,True,False,True]).reset_index(drop=True)
t=sorted(z.t.unique())
assert len(t)==136 and len(z)==len(t)*512
for j,pair in enumerate(pairs):
    assert list(z[z.pair==pair].nlargest(1,'absD').sites)
    s=z[z.board&(z.pair==pair)&(z.m==2)].nlargest(1,'absD').iloc[0]
    assert s.sites==['37','36'][j] and s.t==[735.,655.][j]
body={'t':t,'star':targets.tolist(),'local':sorted(b.t.unique()),'d':z[['D','TV']].to_numpy().reshape(2,len(t),2,128,2).tolist()}
Path("M1_signs.html").write_text(Path('viewer.html.in').read_text().replace('__DATA__',json.dumps(body,separators=(',',':'))))
# Physical times are discrete. Draw marks only.
ink='#162e42'; gray='#52667a';teal='#007c74';orange='#c35b19';blue='#3b579d'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.labelcolor':gray,'xtick.color':gray,'ytick.color':gray,'text.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#b1bec9','axes.axisbelow':True})
fig,ax=plt.subplots(2,2,figsize=(13.2,8.5),gridspec_kw={'height_ratios':[1,1]})
fig.subplots_adjust(top=.845,left=.077,right=.975,bottom=.118,wspace=.205,hspace=.49)
fig.text(.03,.94,'Фаза двух слов в знаках семи маятников',fontsize=22,fontweight='bold')
fig.text(.03,.90,'Пассивная M1   /   вакуум   /   по 128 наборов в каждый момент   /   у одного знака контраст строго нулевой',color=gray,fontsize=12)
for j,pair in enumerate(pairs):
    a=ax[0,j];v=u[(u.pair==pair)&u.board]
    for m,color,marker in [(6,blue,'o'),(4,orange,'s'),(2,teal,'^')]:
        w=v[v.m==m].groupby('t').absD.max()
        a.scatter(w.index,w.values,s=15 if m!=2 else 21,c=color,marker=marker,edgecolors='none',label=str(m)+' знаков' if m==6 else str(m)+' знака')
    a.set_yscale('log');a.set_xlim(312,808);a.set_ylim(3e-5,.5)
    a.set_xticks([320,400,480,560,640,720,800]);a.grid(axis='y',color='#e0e6e8')
    a.set_ylabel('Максимум |Δ|');a.set_xlabel('Время, с')
    a.set_title(pair+'   ·   произведения знаков',loc='left',fontweight='bold',fontsize=13,pad=10)
    a.legend(loc='lower center',ncol=3,frameon=False,fontsize=10,columnspacing=1,handletextpad=.15)
    a=ax[1,j];d=q[(q.pair==pair)&q.primary];x=np.arange(1,8)
    for board,dx,c,label in [(True,-.18,teal,'M1'),(False,.18,'#a6b6c5','Связь отключена')]:
        h=d[(d.board==board)&(d.m>0)].groupby('m').TV.max().to_numpy()
        a.bar(x+dx,h,width=.345,color=c,label=label)
    a.set_title(pair+'   ·   все сочетания при t* = '+('%.5f'%targets[j]).replace('.',',')+' с',loc='left',fontweight='bold',fontsize=13,pad=10)
    a.set_ylim(0,.283);a.set_ylabel('Максимум TV');a.grid(axis='y',color='#e0e6e8')
    a.set_xticks(x);a.set_xlabel('Число считанных знаков')
    a.set_yticks([0,.05,.1,.15,.2,.25],['0','0,05','0,10','0,15','0,20','0,25'])
    a.legend(loc='upper left',frameon=False,fontsize=10)
    a.text(.045,.42,'У пяти знаков TV до\n'+['0,000182','0,0000854'][j],transform=a.transAxes,color=teal,fontsize=12,va='center')
fig.text(.03,.032,'Сверху — отдельные моменты с шагом 5 с. Снизу — различимость по полному распределению выбранных битов. Успех равен (1 + TV) / 2.',color=gray,fontsize=10)
fig.savefig('M1_signs.png',dpi=155)

# Unique times. Centers 645,665 have a higher resolution recalculation.
save(z[['pair','t','stage','board','m','mask','sites','D','absD','TV','N5']],'combined')
assert len(z)==69632
summ=[]
for (p,t0,bo),d in z.groupby(['pair','t','board']):
    assert len(d)==128
    bysize=d.groupby('m').TV.max()
    lo=bysize[bysize>=bysize[7]-1e-12].index.min()
    assert np.min(np.diff(bysize))>=-1.e-12
    assert np.max(abs(d.loc[d.m%2==1,'D']))==0
    assert d.loc[d.m==1,'TV'].max()==0
    if not bo:
        assert bysize[:6].max()==0
    for i in range(8):
        f=d[d.m==i]
        h=f.loc[f.absD.idxmax()];g=f.loc[f.TV.idxmax()]
        summ.append(dict(pair=p,t=t0,board=bo,m=i,subsets=len(f),above1e_11=int(sum(f.absD>1e-11)),
                         sites=h.sites if h.absD>0 else '-',D=h.D,absD=h.absD,TVsites=g.sites if g.TV>0 else '-',
                         TV=g.TV,TVall=bysize[7],best_Pguess=(1+g.TV)*.5,min_m_to_match_7=lo))
sm=pd.DataFrame(summ);save(sm,'combined_best')
for j,p in enumerate(pairs):
    e=sm[sm.board&(sm.pair==p)]
    assert e[e.t==targets[j]].above1e_11.sum()==63
    assert e.min_m_to_match_7.min()==[6,4][j]
print(sm[sm.board&(sm.m==7)].groupby(['pair','min_m_to_match_7']).size())
