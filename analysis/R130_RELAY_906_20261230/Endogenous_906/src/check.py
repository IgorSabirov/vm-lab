from confirm import *
def read(fromfile):return list(csv.DictReader(open('out/'+fromfile+'.csv')))
def ids(a):return {(q['word'],q['sign'])for q in a}
r=read('rays');t=read('targets');q=read('coincidence');p=read('bounded')
assert not read('unproved')and not read('rejected')
assert (len(t),len(r),len(p))==(4333,501,3832)
assert set(q0['sign']for q0 in r)=={'-1'}
assert sum(x['initial']=='0'for x in r)==249
assert {x['word']for x in r if x['initial']=='0'}=={x['word']for x in t if x['word']in set(a['word']for a in r)and x['sign']=='-1' and not isfull({(i//3,i%3):divmod(int(h,16),4)for i,h in enumerate(x['first_table'])})}
assert ids(r)|ids(p)==ids(t)
assert set(q0['word']for q0 in p if q0['sign']=='1')==set(q0['word']for q0 in p if q0['sign']=='-1')
early=ids(read('locks'))
assert len(early)==4273 and early<=ids(t)and len(early&ids(r))==441
assert sum(int(a['words'])for a in read('expanded'))==398034
assert not any(int(a['short'])for a in read('expanded'))
assert len(q)==501 and {a['word']for a in q}=={a['word'] for a in r}
controls={x['word']:x for x in t if x['sign']=='-1'}
for a in q:
    assert (a['DY_code_a']=='1')==a['merger'].startswith('0')
    assert (a['both']=='1')==(a['merger']=='02')
    assert a['DY_code_a']==controls[a['word']]['exact']
    assert a['both']==controls[a['word']]['canonical']
assert [sum(int(x[u])for x in q)for u in ('DY_injective','DY_code_a','both')]==[311,97,32]
assert len({x['orbit']for x in q if x['both']=='1'})==7
assert len(read('orbits'))==25 and not any(int(x['locked_lines_plus'])for x in read('orbits'))
print('on either sign',len(p)//2,'bounded. Backward 501 growing, 311 injective, 97 exact, 32 aligned')
assert len(read('weaker'))==len(read('controls'))==4420
one={1:set(),-1:set()}
for x,y in zip(read('weaker'),read('controls')):
    assert (x['word'],x['sign'])==(y['word'],y['sign'])
    if x['result']=='period':assert x['period']==y['period']
    elif x['result']=='slip':assert x['t_mismatch']==y['first_slip']
    elif x['result']=='vary':assert int(y['first_slip'])>=256
    else:
        assert x['result']=='fixed' and y['first_slip']=='-1' and int(x['slope'])>0
        one[int(x['sign'])].add(x['word'])
        if y['code']=='1':assert (x['word'],x['sign'])in ids(r)
for x in r:
    if (x['word'],x['sign']) in early:one[-1].add(x['word'])
assert [len(one[s])for s in (1,-1)]==[498,1606]
assert not one[1]&one[-1]
print('triggered by first screen, one carrier on growing tails',len(one[1]),len(one[-1]),'overlap empty')
for row in csv.DictReader(open('inputs/shift.csv')):
    if row['h']=='77'and row['channels']in('DY','DYE'):
        assert int(row['not_returned_ambiguous'])==(579594 if row['channels']=='DY'else 0)
print('controls checked')
