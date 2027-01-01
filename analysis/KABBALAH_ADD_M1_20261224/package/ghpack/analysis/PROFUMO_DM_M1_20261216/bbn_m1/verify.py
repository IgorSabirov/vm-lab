from pathlib import Path
import json, numpy as np
def read(key):
    return np.genfromtxt('out/'+key+'.csv',delimiter=',',names=True,dtype=None,encoding='utf-8')
def test(name,x,tol):
    print(name, x, '<',tol)
    assert 0<=x<tol,(name,x,tol)
a=read('dense_base');b=read('dense_scaled')
for key,mult in [('f',1),('Tg',1),('H',1),('Tfront',1),('v',.5),('area_c_per_s',2),('J0',8),('J1',4),('J2',2),('J3',1)]:
    test('symmetry '+key,np.max(abs(b[key]-mult*a[key]))/max(abs(b[key])),1e-7)
test('df/dt',np.max(abs(a['fdot']-a['area_c_per_s']*a['v'])),1e-12)
times=read('crossings')
for fraction in (.1,.5,.9,.99):
    q=times[(times['tag']=='base')&(times['target']==fraction)]
    test('root solver '+str(fraction),np.ptp(q['time_s']),1e-7)
r=read('quadrature')
test('quadrature',r['df'][-1],3.e-6)
archive=json.loads(Path('inputs/rates.json').read_text())
raw=read('abundances')
for engine in ['linx','primat']:
    for k in ('Yp','D_H'):
        test('old mesh vs '+engine+' '+k,abs(raw[k][1]/archive[engine][k]-1),1e-5)
y=read('outputs_base');z=read('outputs_scaled')
for k in ('Yp','D_H'):
    test('matched '+k,max(abs(z[k]/y[k]-1)),2.e-6)
    test('cross-method '+k,abs(y[k][-2]/y[k][-1]-1),2.e-6)
for tag in ['base','scaled','constants','less_heat','speed_only']:
    test('budget '+tag,max(read('full_'+tag)['energy_err']),1.e-7)
    test('baryon '+tag,max(read('outputs_'+tag)['baryon_error']),1.e-9)
for tag in ['base','scaled']:
    c=read('two_point');sel=(c['tag']==tag)&(c['r_light_s']==.0001)
    test('geometry inversion '+tag,max(abs(c['relative_error'][sel])),1.e-5)
e=read('equal_period')
test('equal periods',np.ptp(e['T']),1.e-10)
test('linear stability',max(e['multiplier']),1.)
def ticks(load,kick):
    return e[(e['load']==load)&(e['kick']==kick)]['dt_ns'].reshape(3,6)
for load in ('A','tuned'):test('kick sign '+load,np.max(abs(ticks(load,.35)-ticks(load,-.35))),1.e-3)
dif=ticks('A',.35)-ticks('tuned',.35)
test('kick',np.max(abs(dif[:,0]-51.116)),.001)
test('repeat 6',np.ptp(dif[:,5]),.001)
print('PASS')
