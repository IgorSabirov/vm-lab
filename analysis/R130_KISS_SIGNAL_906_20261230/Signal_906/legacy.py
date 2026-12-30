"""Re-run the older affine-class verifier on every certified anchor and compare all durations."""
from basic import read,save
import induct as J
from collections import defaultdict
def main():
    J.setlaw('G')
    steps=defaultdict(list)
    for u in read('growth/steps.csv'):
        steps[u['word'],u['sign']].append([int(u['dt']),int(u['ddt'])])
    table=[]
    for u in read('growth/summary.csv'):
        w=u['word'];s=int(u['sign']);n=int(u['length_preI']);p=tuple(map(int,u['positions'].split()))
        g=int(u['growth']);c=tuple(map(int,u['colors']))
        y=tuple(i+j for i,j in zip(p,map(int,u['delta_positions'].split())))
        result=J.prove((n,p,c),(n+g,y,c),int(u['blocks']),6,s)
        assert result['durations']==steps[w,u['sign']]
        assert result['duration0']==int(u['duration']) and result['duration_slope']==int(u['slope'])
        assert result['kappa']==u['kappa']
        table.append(dict(word=w,s=s,g=g,blocks=result['period_blocks'],a=result['duration0'],b=result['duration_slope'],
            counts=' '.join(map(str,result['counts'])),passages=result['passages_per_pair'],kappa=result['kappa']))
    print('All durations and growth coefficients agree.')
    save('data/legacy.csv',table)
if __name__=='__main__':main()
