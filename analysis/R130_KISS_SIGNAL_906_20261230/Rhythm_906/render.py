from verify import read,BASE
import json
rows=read('data/rhythm49.csv')
p={(r['word'][2]+r['word'][6],r['sign']):r for r in read('periods/periods.csv')}
loc={(r['centres'],r['sign']):r for r in read('local/trials.csv')if r['d']=='2'}
a={}
for r in rows:
    w,s=r['w'],r['sign'];q=p[w,s]
    a.setdefault(w,{})[s]=[r['lengths'],int(r['excess']),r['original'],r['at23'],r['at46'],int(r['first']),int(r['second']),
                            int(loc[w,s]['sensor']),int(q['period_mask']),int(q['period_port']),r['first_phase_miss_after23']]
assert len(a)==49
(BASE/'REPORT.html').write_text((BASE/'base.html').read_text().replace('__DATA__',json.dumps(a,separators=(',',':'))))
