"""Render the standalone Russian report from the retained comparisons."""
import csv,json,sys
from pathlib import Path
root=Path(__file__).resolve().parent
def read(k):
 with (root/k).open()as f:return list(csv.DictReader(f))
def vec(r):return [float(r[k])for k in ('D','Y','Li')]
def fmt(x,d=3):
 return f'{x:+,.{d}f}'.replace(',',' ').replace('.',',').replace('-','−')
changes=read('results/changes.csv')
X={}
for r in changes:X.setdefault(r['src']+'|'+r['dst'],{})[r['part']]=vec(r)
cool={}
for r in read('results/cooling.csv'):
 if r['scheme']=='A'and r['q']=='3200':cool.setdefault(r['name'],{})[r['term']]=vec(r)
st={}
for r in read('audit/stress_signed.csv'):
 st.setdefault(r['src']+'|'+r['dst'],{})[r['channel']]=float(r['plus'])
for k,o in X.items():
 a,b=k.split('|')
 for j,v in cool[b].items():
  if j!='heat':o[j]=[w-i for w,i in zip(v,cool[a][j]if a else [0]*3)]
 if k in st:o['old']=[st[k][i]for i in ['D','Y','Li']]
assert len(X)==18
def table(title,rows,n=3,headers=['D/H','Yₚ','⁷Li/H']):
 s='<div class="scroll"><table><thead><tr><th>'+title+'</th>'+''.join('<th>'+h+'</th>'for h in headers)+'</tr></thead><tbody>'
 for name,row in rows:
  s+='<tr><td>'+name+'</td>'+''.join('<td>'+fmt(x,n)+'</td>'for x in row)+'</tr>'
 return s+'</tbody></table></div>'
def take(k,labels,d=3):return table('Величина',[(nm,X[k][key])for nm,key in labels],d)
h=X['|H']
def stages(v):return [('Только фон¹',[i+j for i,j in zip(v['heat'],v['ccr'])]),('Средняя Tν в слабых реакциях',v['mean_corr']),('Электронная Tνₑ без формы',v['no_shape_corr']),('Tνₑ и форма NEVO',v['corrected'])]
caption={'|zero':'Без источника','|QD':'QD · эталон','|M':'M · метроном','|H':'H · BH1','|H_equal':'H · Nэфф как у QD','|MH':'MH','|VQMH':'VQMH','|VQMH_dose':'VQMH · доза как у MH','|VQMH_neff':'VQMH · Nэфф как у MH','|VQM_neff':'VQM · Nэфф как у M','zero|QD':'Без источника → QD','QD|H':'QD → H','QD|H_equal':'QD → H · равный Nэфф','QD|M':'QD → M','MH|VQMH':'MH → VQMH','MH|VQMH_dose':'MH → VQMH · равная доза','MH|VQMH_neff':'MH → VQMH · равный Nэфф','M|VQM_neff':'M → VQM · равный Nэфф'}
assert set(caption)==set(X)
dd=''.join('<option value="'+k+'"'+(' selected' if k=='QD|H'else '')+'>'+name+'</option>'for k,name in caption.items())
s=(root/'methods/template.html').read_text()
for name,body in {
'steps':table('Накопленный сдвиг H',stages(h)),
'contrast':take('QD|H',[('Аргумент таблицы, режим 2','old'),('Tν при фиксированной Tγ, на LINX','original'),('Tν при фиксированной Tγ, прямые интегралы','direct'),('Общая замена слабых скоростей²','shared'),('Адаптация к каждой истории²','adapted'),('Сумма двух последних строк²','net')]),
'cool':take('|H',[('Барионная плотность','rho_b'),('Изменение истории источника','source'),('Плотность ν в расширении','nu'),('Обмен Q в законе охлаждения','Q'),('Взаимодействие плотности и Q','interaction'),('Сумма при общих слабых скоростях','heat')]),
'sign':table('История',[(caption[k],[v['no_shape'][1],v['no_shape_corr'][1],v['corrected'][1]])for k,v in X.items()if k.startswith('|')],2,['Без формы¹','Без формы²','С формой²']),
'colors':take('MH|VQMH_neff',[('Исходная разность LINX','at_linx'),('Сдвиг аргумента, добавка','old'),('Только Tν, добавка','original'),('Полная замена по отношению скоростей, добавка','net'),('Итог на LINX','at_transfer'),('Итог прямых интегралов','at_spec')],5),
'pairs':table('Изменение при добавлении формы',[(caption[k],X[k]['shape'])for k in ('|zero','|QD','|H','QD|H','QD|H_equal','MH|VQMH','MH|VQMH_dose','MH|VQMH_neff','M|VQM_neff')],5),
'data':json.dumps(X,separators=(',',':')),'options':dd}.items():
 token='@@'+name+'@@';assert s.count(token)==1,token;s=s.replace(token,body)
assert '@@' not in s
Path(sys.argv[1] if len(sys.argv)>1 else root/'Nu_906.html').write_text(s)
