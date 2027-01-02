from waveform import *
def mapone(ph,d,h=.025):
    P=orbit(h)[2];y,s=state(ph,d,h)
    _,_,e=move(y,s,600*P,h)
    j=np.arange(2,min(map(len,e))-4)
    k=int(np.argmin(abs(e[0]-e[2][2])))-2
    lag=(e[0][j+k]-e[2][j])/np.diff(e[2])[j]
    return pd.DataFrame({'phase':ph,'delay':d,'cycle':j[:-1],'lag':lag[:-1],'increment':np.diff(lag)})
def tighter(ph):
    a,b=.016,.021
    while b-a>4e-12:
        c=(a+b)/2
        if outcome(ph,c,.025,False,850)[0]==0:a=c
        else:b=c
    return (a+b)/2
if __name__=='__main__':
    x=pd.read_csv(D/'extrema.csv').iloc[0]
    cases=[x.cusp_phase,.28]
    with ThreadPoolExecutor(2) as ex:critical=list(ex.map(tighter,cases))
    rows=[]
    for ph,d0 in zip(cases,critical):
        for delta in [-.0001,-.000001,0,.000001,.0001]:
            p=mapone(ph,d0+delta);p['offset']=delta;rows.append(p)
        p=mapone(ph,.018);p['offset']=.018-d0;rows.append(p)
    data=pd.concat(rows);data.to_csv(D/'tick_map.csv',index=False)
    print(data.query('offset==0 and cycle in [10,20,40,60,80,100,120,160,200,300]').to_string(index=False))
