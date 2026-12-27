"""Управляющая запись в масочном QD. Python 3.10+, без зависимостей.
Запуск: python3 Control_906.py
Сверка с источником: python3 Control_906.py Vlasov_ADD.zip
Источник QD — Edge906/inputs/rule.py, копия в Vlasov_ADD.zip.
Здесь нумерация фиксирована в движущейся сетке. Слова не факторизуются
по вращению. Все подготовленные состояния имеют нулевое излучение.
"""
from itertools import product
from pathlib import Path
import hashlib,sys,zipfile
assert __debug__, "Запускайте без -O"
def mask(s):return tuple(int(i,16) for i in s)
def word(w):return ''.join(format(x,'X') for x in w)
def matter(w):return tuple(x&3 for x in w)
def z(w):return tuple(int(x==3) for x in matter(w))
def delta(w):
    r=z(w)
    return tuple(r[i-1]-r[(i+1)%len(w)] for i in range(len(w)))
# В масочных состояниях 0...15 перестановка из двух 4-циклов.
pi=(0,9,1,3,4,13,2,7,8,6,5,11,12,14,10,15)
inv=tuple(pi.index(i) for i in range(16))
def collide(w,s):
    return tuple((pi[x] if h*s==1 else inv[x] if h*s==-1 else x)
                 for x,h in zip(w,delta(w)))
def move(w,s):
    return tuple((x&10)+(w[(i+s)%len(w)]&5) for i,x in enumerate(w))
def step(w,s=1):
    return move(collide(w,1),1) if s==1 else collide(move(w,-1),-1)
def check():
    ref=None
    if len(sys.argv)>1:
        import types
        with zipfile.ZipFile(Path(sys.argv[1])) as f: src=f.read('inputs/rule.py')
        assert hashlib.sha256(src).hexdigest()=='141e69b60e8e8348c73935fd95e5d3aaf5f1ca0cc9ecfacb8d1b32179857d6c4'
        ref=types.ModuleType('edge906_rule')
        exec(compile(src,'inputs/rule.py','exec'),ref.__dict__)
    for w in product(range(16),repeat=3):
        for s in (-1,1):
            assert step(step(w,s),-s)==w
            if ref:assert step(w,s)==ref.step(w,s)
    print('4096 triples / inverse PASS / reference', 'PASS' if ref else 'not supplied')
    print('p q | t0  t1  t2  t3  | z3  | delta3     | t4')
    observed=set()
    for p,q in product(range(2),repeat=2):
        w=(2-p,1+q,3)
        h=[w]
        for _ in range(4):h.append(step(h[-1]))
        assert h[1]==(8*p+4*q,3,3)
        assert h[2]==(1+8*p,3,2+4*q)
        assert matter(h[1])==(0,3,3) and matter(h[2])==(1,3,2)
        assert delta(h[2])==(-1,0,1)
        assert collide(h[2],1)==(2-p,3,1+q)
        assert h[3]==(3-2*p,3-q,p+2*q)
        assert z(h[3])==(1-p,1-q,p*q)
        assert delta(h[3])[0]==p*q-(1-q)
        assert delta(h[3])[1]==1-p-p*q
        # При p=q=1 оба соседних одиночных порта реально меняются в D.
        if p*q:assert collide(h[3],1)==(9,6,3)
        observed.add(matter(h[3]))
        print(p,q,'|',*(word(v) for v in h[:4]),'|',word(z(h[3])),'|',delta(h[3]),'|',word(h[4]))
        for t in range(4,0,-1):assert step(h[t],-1)==h[t-1]
    assert len(observed)==4
    # Второй контроль на одной орбите без смены входа.
    v=mask('023');orbit=[]
    while v not in orbit:
        orbit.append(v);v=step(v)
    assert v==orbit[0] and len(orbit)==15
    assert [word(orbit[i]) for i in (3,6)]==['360','324']
    assert matter(orbit[3])==matter(orbit[6])==mask('320')
    assert [word(matter(orbit[i])) for i in (4,7)]==['221','301']
    print('023 / period 15:', ' '.join(map(word,orbit)))
    # Полное множество, достижимое из всех входов без излучения, на 1..3 узлах.
    for n in (1,2,3):
        seen=set();answers={}
        for w in product(range(4),repeat=n):
            while w not in seen:
                seen.add(w)
                u=step(w)
                answers.setdefault(matter(w),set()).add(matter(u))
                w=u
        max_out=max(map(len,answers.values()))
        assert max_out==[1,1,4][n-1]
        print('N, matter seeds, reached, max # distinct next matter states:',n,4**n,len(seen),max_out)
    # Без начальных двойных узлов, без записи и без управления. Одинаковый состав.
    # Свидетель найден поиском. Минимальность длины для этого опыта не заявляется.
    pair=[]
    for x in ['1111212','1111122']:
        h=[mask(x)]
        assert z(h[0])==(0,)*7 and delta(h[0])==(0,)*7
        for t in range(8):
            w=step(h[-1])
            assert step(w,-1)==h[-1]
            if ref:assert w==ref.step(h[-1],1) and ref.step(w,-1)==h[-1]
            h.append(w)
        assert any(z(h[1])) and any(delta(h[1]))
        assert word(matter(h[6]))=='0011133' and word(matter(h[7]))=='0111132'
        pair.append(h)
        print('N=7:', ' '.join(map(word,h)), 'matter t8',word(matter(h[8])))
    assert sorted(pair[0][0])==sorted(pair[1][0])
    assert [word(matter(h[8])) for h in pair]==['1110330','1110322']
    print('PASS')
if __name__=='__main__':check()
