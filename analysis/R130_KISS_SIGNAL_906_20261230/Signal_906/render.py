from basic import BASE,read
import json
table={}
for r in read('data/performance.csv'):
    key='/'.join(r[k]for k in ['sign','d','predictor','positive'])
    table[key]=[int(r[k])for k in ['TP','FP','FN','TN']]
assert len(table)==192
(BASE/'REPORT.html').write_text((BASE/'base.html').read_text().replace('__DATA__',json.dumps(table,separators=(',',':'))))
