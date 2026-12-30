"""Secondary check on the grid hits. Match expected nominal dose, with no fit to D or Neff."""
from analysis import *
def matched():
    main=database()
    M=K.build(WORK,'B',-1)
    G=list(vectors(-1));hits=[]
    for f in [32.,64.]:
        a=tensor(-1,main[f])
        for j,g in enumerate(G,1):
            x=contrast(a,g)
            if abs(x['rel'])<.012:continue
            units=341+sum(K.apply(M['B'],g))
            assert units!=341
            hits.append((f,j,g,x,units,f*341/units))
    assert len(hits)==15
    scan('dose_runs.csv',scales=sorted({h[-1]for h in hits}))
    extra=database('dose_runs.csv');out=[]
    for f,j,g,x,units,f1 in hits:
        a=tensor(-1,extra[f1])
        sel=a[np.array(g),np.arange(24)].mean(axis=(0,1))
        out.append(dict(ID='M%02d'%j,F_control=f,dose_units=units,F_matched=f1,original=x['rel'],
                        matched=sel[0]/x['D0']-1,D5_control=x['D0'],D5_matched=sel[0],N_control=x['N0'],N_matched=sel[4]))
    save('dose.csv',out)
    print(max(out,key=lambda r:abs(r['matched'])))
if __name__=='__main__':matched()
