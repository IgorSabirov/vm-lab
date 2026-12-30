"""Single unequal preparation 8,1222. Both orientations of time tested separately."""
from mixed import *
assert __debug__
laws={r['code']for r in csv.DictReader(open('direct.csv'))}
for r in csv.DictReader(open('sectors.csv')):
    if (r['N'],r['load'])==('8','1222') and int(r['loop']):
        for s in (1,-1):check(r['law'],8,s,r['x'],r['y'],int(r['loop']),'1222')
        laws.remove(r['law'])
assert len(laws)==3
p='018D549C2FA7BE36'
for s in (1,-1):check(p,8,s,'0005A0A4','000A405A',52,'1222')
laws.remove(p)
p='012F45EBA78D63C9'
rev=dict(zip(parse(p),map(decode,range(16))))
assert all(rev[i,0]==(i,0) for i in range(4)) and all(rev[0,i]==(0,[0,1,3,2][i])for i in range(4))
def words(t):
    z=['012'+pair+'0'*t+'404'for pair in ('A8','8A')]
    return [parse(x)for x in z[::(-1)**t]]
a,b=words(0)
assert weight(a)==weight(b)=='1222'and orbit(a)!=orbit(b)
for t in range(64):
    a,b=words(t)
    assert b==tuple((i,[0,1,3,2][j])for i,j in a)
    for x,y in zip((a,b),words(t+1)):assert rot(tick(x,rev,-1))==rot(y)
laws.remove(p)
law,=laws
for load in ('1222','2122'):
    states=seeds(8,load)
    assert len(states)==21952 and len(set(map(orbit,states)))==len(states)
    v=[scan(states,law,s)for s in (-1,1)]
    assert v==[21,32]
    print('8',load,law,len(states),v,flush=True)
