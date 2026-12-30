from blocks import *
if __name__=='__main__':
    forecasts=json.loads((R/'forecasts.json').read_text())
    for label in ['length100','odd','even']:
        w=forecasts[label]['word']
        for s in [1,-1]:
            c=predict(w,s)
            print(label,s,c.get('kappa'),c.get('steps'),c.get('anchor'),c.get('state'),c.get('delta_x'),c.get('duration0'),c.get('counts'),c.get('passages_per_pair'),flush=True)
            (root/f'{label}_{s}.json').write_text(json.dumps(c,separators=(',',':'))+'\n')
