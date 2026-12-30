from blocks import *
if __name__=='__main__':
    for s in [1,-1]:
        for m in range(11):
            w='233'+'0'*(2*m)
            c=predict(w,s)
            print(s,m,c.get('kappa'),c.get('steps'),c.get('anchor'),c.get('state'),c.get('delta_x'),c.get('period_blocks'),c.get('duration0'),c.get('counts'),c.get('passages_per_pair'),c.get('bounded_period'),flush=True)
            (root/f'{m}_{s}.json').write_text(json.dumps(c,separators=(',',':'))+'\n')
