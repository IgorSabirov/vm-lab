import itertools, pathlib
out=[]
for a,b in [('300211020','310200021'),('3002110200','3102000201'),('3002110200','3102000210'),('3002011020','3102000021'),('3002101020','3102000021'),('3002110020','3102000021')]:
 for i,j in itertools.permutations(range(1,len(a)),2):
    if (int(a[i])|int(b[i]))&1 or (int(a[j])|int(b[j]))&2:continue
    for c in [a,b]:
        x=list(map(int,c));x[i]+=4;x[j]+=8
        out.append('test%d X %s 64 1'%(len(out),''.join(format(w,'x') for w in x)))
pathlib.Path('seeds/moreMatch.txt').write_text('\n'.join(out)+'\n')
print(len(out))
