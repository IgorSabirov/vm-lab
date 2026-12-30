from load import *
pair=(ROOT/'pair.txt').read_text().split()
def tasks():
    for t in pair:yield t,'frames'
    for q in ['000','a142','h090','q090']:
        for t in pair:yield t[:5]+q,'run'
    for i in range(24):yield f'{i:02d}_p_a215','run'
if __name__=='__main__':
    if len(sys.argv)==1:
        for t,what in tasks():print(t,what)
    else:probe_body(sys.argv[1],sys.argv[2]=='frames')
