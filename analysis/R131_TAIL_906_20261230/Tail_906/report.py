"""Build a self-contained Russian HTML report from the retained calculations."""
import csv,json,sys
from pathlib import Path
root=Path(__file__).resolve().parent
def rd(name):
 with (root/name).open()as f:return list(csv.DictReader(f))
def base(x):return x['scheme']=='A'and x['q']=='3200'and x.get('table','L')=='L' and x.get('mode','shape')=='shape'
allout={x['name']:x for x in rd('results/control.csv')if base(x)}
cuts={(x['name'],x['at']):x for x in rd('results/cuts.csv')if base(x)}
def num(v,d=3):return f'{v:+,.{d}f}'.replace(',',' ').replace('.',',').replace('-','−')
def table(head,rows,d=3):
 s='<div class="scroll"><table><thead><tr>'+''.join('<th>'+v+'</th>'for v in head)+'</tr></thead><tbody>'
 for title,vals in rows:s+='<tr><td>'+title+'</td>'+''.join('<td>'+num(float(x),d)+'</td>'for x in vals)+'</tr>'
 return s+'</tbody></table></div>'
fields=['D','Y','Li','He3late']
headers=['D/H','Yₚ','⁷Li/H','³He/H']
def ab(k,i,x):return float(allout[k][x]if i=='hot'else cuts[k,i]['tail_'+x])
mn=['zero','QD','H','H_equal','M','MH','VQMH','VQMH_dose','VQMH_neff','VQM_neff']
labels=['Без источника','QD','H','H · Nэфф как у QD','M','MH','VQMH','VQMH · доза как у MH','VQMH · Nэфф как у MH','VQM · Nэфф как у M']
def intervals(a):
 t=['hot','1200','1000','800','600','400','300','200','150','100','80','64','end']
 result=[]
 for i,j in zip(t,t[1:]):
    title='Выше 1 200'if i=='hot'else 'Ниже 64'if j=='end'else i+'–'+j
    result.append([title]+[ab(a,i,x)-ab(a,j,x)for x in fields])
 return result
allsel={L:intervals(a)for L,a in zip(labels,mn)}
for a,b in [('QD','H'),('QD','H_equal'),('MH','VQMH_neff'),('M','VQM_neff')]:
 allsel[a+' → '+labels[mn.index(b)]]=[[i[0]]+[b1-a1 for a1,b1 in zip(i[1:],j[1:])]for i,j in zip(intervals(a),intervals(b))]
for k,w in allsel.items():
 assert len(w)==12
screen=rd('results/he3_test.csv')
def comparison(a,t):
 row=next(r for r in screen if r['src']==a and r['mode']==t and r['q']=='3200'and r['scheme']=='A'and r['table']=='L')
 return [row[k]for k in fields]
s=(root/'methods/template.html').read_text()
for token,markup in {
 'degen':table(['Пара и выбор формы']+headers,[(name,comparison(m,t))for m,t,name in [('MH','full','С BH1, обе полные'),('MH','common','Обе × 0,897006'),('MH','reduced','Только VQMH × 0,897006'),('M','full','Без BH1, обе полные'),('M','other_fit','Только VQM × 0,897006'),('M','reduced','Только VQM × 0,936078')]],4),
 'denom':table(['Выход H','Числитель','Знаменатель','Итог'],[({'D':'D/H','Li':'⁷Li/H','He3late':'³He/H'}[x['channel']],[x['numerator'],x['minus_logH'],x['ratio']])for x in rd('results/denominator.csv')if x['name']=='H']),
 'flavors':table(['Вклад в H']+headers[:3],[(label,[next(x for x in rd('results/flavors.csv')if x['name']=='H'and base(x))[key+y]for y in fields[:3]])for label,key in [('νₑ','sym_nu_'),('Анти-νₑ','sym_bar_'),('Сумма','shape_')]]),
 'tail':table(['Ниже Tγ, кэВ']+headers,[(label,[ab('H',k,x)for x in fields])for label,k in [('800','800'),('400','400'),('200','200'),('150','150'),('100','100'),('82,764 · выпуск','first'),('64','64')]],6),
 'data':json.dumps(allsel,separators=(',',':'),ensure_ascii=False),
 'opts':''.join('<option'+(' selected' if label=='H'else '')+'>'+label+'</option>'for label in allsel)
 }.items():
    x='@@'+token+'@@';assert s.count(x)==1,x;s=s.replace(x,markup)
assert '@@' not in s
Path(sys.argv[1]if len(sys.argv)>1 else root/'Tail_906.html').write_text(s)
