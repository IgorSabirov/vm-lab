from common import *
def signed(z,s):
 # Position is counted from B in the direction opposite to A motion.
 y=d.step(z,s)[0];pos={};cols={};n=len(y)
 for j,(m,u,v)in enumerate(y):
  if u!=None:pos[u]=j;cols[u]=(m&1)+((m>>1)&2)
  if v!=None:pos[7]=j;cols[7]=((m>>1)&1)+((m>>2)&2)
 return n,tuple(s*(pos[i]-pos[7])%n for i in range(8)),tuple(cols[i] for i in range(8))
def aff(v):return [v.a,v.b]if isinstance(v,a.Aff)else [v,0]
def action(z,s):
 n,x,c=z
 active=[]
 for i in range(7):
  if c[i]!=c[7]or c[i]==3:continue
  left,right=(i,7)if c[i]==(1 if s==1 else 2)else (7,i)
  if x[i]==x[7]:active.append((i,c[i],1))
  elif x[7]not in x[:7] and a.mod(x[right]-x[left],n)==1:active.append((i,c[i],-1))
 return active
def common(s):
 # Joint induction using physical labels, including the ones carried through the intervention.
 t,r,g,b,k=(219,26,2,36,4) if s==1 else (62,39,2,57,6)
 names=('X','Y','DX') if s==1 else ('X','Y')
 initial=[move(z,s*t)for z in systems()[:len(names)]]
 S=[signed(z,s)for z in initial]
 forms=[];proofs=[]
 for v in S:
  z=v;tt=0
  for _ in range(r):
   dt,z,_=a.tick(z,7,s);tt+=dt
  check=a.prove(v,z,r,7,s)
  assert (check['delta_L'],check['duration0'],check['duration_slope'])==(g,b,k)
  assert tt==b
  n,x,c=v
  forms.append((a.Aff(n,g),tuple(a.Aff(u,w)for u,w in zip(x,check['delta_x'])),c))
  proofs.append(check)
 rows=[];total=a.Aff(0)
 for j in range(r):
  n,x,c=forms[0];ev=action(forms[0],s)
  for z in forms:
   assert z[:2]==(n,x)
   assert action(z,s)==ev
   assert z[2][7]==c[7]
  steps=[a.tick(z,7,s)for z in forms]
  durations=[aff(l[0]) for l in steps]
  assert all(v==durations[0]for v in durations)
  rows.append(dict(j=j,offset=aff(total),n=aff(n),positions=list(map(aff,x)),colors=[list(z[2])for z in forms],
                   active=ev,duration=durations[0]))
  total+=steps[0][0];forms=[h[1]for h in steps]
 assert aff(total)==[b,k]
 return dict(sign=s,anchor=s*t,anchor_words=[word(anchor(z))for z in initial],names=names,delta_length=g,
             duration=[b,k],events=r,block=rows)
def labels(z,l):return [(m,None if u==None else (u+l)%7,v)for m,u,v in z]
def measurements(z,s):
 pre,y=d.step(z,s);T,E,A=clocks(pre,s)
 return y,(T,E,A)
def main():
 W=systems()
 assert len({''.join(sorted(word(z))) for z in W})==1
 assert len({canon(word(z))for z in W})==4
 assert len({geom(z)for z in W})==2 and geom(W[0])==geom(W[1])and geom(W[2])==geom(W[3])
 R=[]
 for a0,b0 in zip(W[:2],W[2:]):
  for i,u in itertools.product(range(16),range(7)):
   z=rot(labels(a0,u),i)
   assert kick(kick(z))==z
   assert kick(z)==rot(labels(b0,u),i)
 for k in range(1,17):
  values=[H(word(z),k)for z in W]
  assert values[0]==values[1]
  R.append([k,*[' '.join(map(str,v))for v,h in values],*[format(h,'.10f') for v,h in values]])
 table('H','k freq_X freq_Y freq_DX freq_DY H_X H_Y H_DX H_DY',R)
 trajectory=[];summary=[];first=[];example=[]
 for s in (1,-1):
  Z=W
  flags=[[],[]]
  assert s==1 or s==-1
  mismatch=[None,None]
  for t in range(1025):
   m=[measurements(z,s) for z in Z]
   events=[h[1] for h in m]
   assert lab(Z[0])==lab(Z[1]) and events[0]==events[1]
   assert all(anchor(move(h[0],-s))==anchor(z)for z,h in zip(Z,m))
   for i,mask in enumerate((11,7)):
    if (mask in [r[0]for r in Z[0]])!=(mask in [r[0]for r in Z[1]])and mismatch[i]==None:mismatch[i]=s*t
   U=[len(z)for z in Z];G=[geom(z)for z in Z]
   same=[int(G[i]==G[i+2])for i in range(2)]
   sameT=[int(events[i]==events[i+2]) for i in range(2)]
   sameP=[int(lab(Z[i])==lab(Z[i+2]))for i in range(2)]
   for i in range(2):flags[i].append(same[i])
   if t==0:assert same==[0,0]
   if s==1 and t>=103:assert same[0] and sameP[0] and sameT[0]
   if s==1 and t==102:assert not same[0]
   trajectory.append([s,t,*U,*same,*sameP,*sameT])
   if t<=112 or t in (219,62,256,512,1024):
    example.append([s*t,*[word(anchor(z))for z in Z],*G,*[json.dumps(r,separators=(',',':'))for r in events]])
   if s==1 and t==103:
    assert sum(m[0]!=n[0]for m,n in zip(anchor(Z[0]),anchor(Z[2])))>0
   Z=[h[0]for h in m]
  first.append([s,*mismatch])
  summary.append([s,*[sum(v)for v in flags],*U])
 table('tracks','sign j X Y DX DY GX GY taggedX taggedY clocksX clocksY',trajectory)
 table('words','time X Y DX DY GX GY GDX GDY ev_X ev_Y ev_DX ev_DY',example)
 table('finite','sign GX_matches GY_matches X Y DX DY',summary)
 table('colour','sign q13_first q31_first',first)
 print('1025 slices',summary,'first optical bits',first)
 (out/'common.json').write_text(json.dumps([common(s) for s in (1,-1)],indent=2)+'\n')
 print('All checks passed')
if __name__=='__main__':main()
