"""Reproduce the supplied cells and check their claims by separate constructions."""
import contextlib
import hashlib
import io
import itertools
import json
import re
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/'INPUT.txt'
SOL = HERE.parent/'PR222_PR223_BRIDGE_20261128'/'sol_spectrum'


def replay():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == '29c07479dc2429acdbdc13374d2d9b75bf1387a05d0d9208f157819187d6108a'
    lines = SOURCE.read_text().split('\n')
    out = []
    for author, start, end, first, last in [('Grok',152,229,230,245), ('Qwen ABC',1260,1330,1333,1349),
                                          ('Qwen DE',1350,1419,1422,1440)]:
        program = '\n'.join(lines[start-1:end])
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            exec(compile(program,f'{author} L{start}-{end}','exec'),{})
        got = output.getvalue().strip()
        reference = '\n'.join(lines[first-1:last]).removeprefix('PY').strip()
        if got != reference:
            # Platform-dependent floating outputs are compared separately from literal labels.
            num = r'(?<![\w])[-+]?(?:\d+\.\d*|\.\d+)(?:e[+-]?\d+)?'
            assert re.sub(num,'@',got) == re.sub(num,'@',reference), (author,got[-230:],reference[-230:])
            assert np.allclose(list(map(float,re.findall(num,got))),list(map(float,re.findall(num,reference))),atol=2e-8,rtol=2e-8)
        out.append({'author':author,'code_lines':[start,end], 'captured_lines':len(got.splitlines()),
                    'stdout_verbatim_match':got==reference})
    return out


def geometry():
    # Koszul formula and matrix commutators on the real Heisenberg algebra [e0,e1]=e2.
    f=np.zeros((3,3,3),int)
    f[0,1,2],f[1,0,2]=1,-1
    connection=np.array([[[(f[i,j,k]-f[j,k,i]+f[k,i,j])/2 for j in range(3)]
                          for k in range(3)] for i in range(3)])
    def section(i,j):
        R=connection[i]@connection[j]-connection[j]@connection[i]-sum(f[i,j,k]*connection[k] for k in range(3))
        return Fr(R[i,j])
    nil=tuple(section(i,j) for i,j in ((0,1),(0,2),(1,2)))
    cases={'Sol':(1,-1,-1),'S3':(1,1,1),'H3':(-1,-1,-1),'S2xR':(1,0,0),'H2xR':(-1,0,0),'Nil':nil}
    output={}
    for name,(x,y,z) in cases.items():
        R=2*(x+y+z)
        ric2=(x+y)**2+(x+z)**2+(y+z)**2
        assert 4*(x*x+y*y+z*z)==4*ric2-R*R
        output[name]=str(Fr(3,10)*(1+2*Fr(ric2,R**2)))
    assert list(output.values())==['9/10','1/2','1/2','3/5','3/5','21/10']
    fits={}
    for metric in json.loads((SOL/'RESULTS.json').read_text())['metrics']:
        variants={'baseline':metric['fit'], **metric['controls']}
        fits[metric['b']]={k: v['A4_over_A0_fit']/v['A2_over_A0']**2 for k,v in variants.items()}
    return {'homogeneous_ratios':output,'nil_sectionals':list(map(str,nil)),
            'ratios_from_archived_free_fits':fits}



def deformations():
    # Independent Ricci contractions through Koszul, including off-diagonal checks.
    def ricci(a,b,c):
        f=np.zeros((3,3,3))
        for i,j,k,value in ((1,2,0,a),(2,0,1,b),(0,1,2,c)):
            f[i,j,k],f[j,i,k]=value,-value
        g=np.array([[[(f[i,j,k]-f[j,k,i]+f[k,i,j])/2 for j in range(3)]
                     for k in range(3)] for i in range(3)])
        ric=np.zeros((3,3))
        for i,j in itertools.product(range(3),repeat=2):
            cur=g[i]@g[j]-g[j]@g[i]-sum(f[i,j,k]*g[k] for k in range(3))
            ric[j,:]+=cur[i,:]
        assert np.allclose(ric,np.diag(np.diag(ric)))
        return ric
    def ratio(ric):
        return .3*(1+2*np.trace(ric@ric)/np.trace(ric)**2)
    samples=[]
    for a in (.5,1,1.5,2,3):
        r=ricci(a,-1,0)
        analytic=.9+1.2*((a-1)/(a+1))**2
        assert np.isclose(ratio(r),analytic)
        samples.append([a,ratio(r)])
    berger=ricci(1,1,2)
    assert np.allclose(np.diag(berger),[0,0,2]) and np.isclose(ratio(berger),.9)
    return {'Sol_brackets_a_minus1_0':samples,'SU2_brackets_1_1_2_Ric':np.diag(berger).tolist(),
            'SU2_ratio':ratio(berger)}


def clock_controls():
    # Two event locations, modeled on a flat 1+1 chart (c=1); two-way radar convention.
    x=3
    t_emit,t_recv=2.,8.
    radar_time=(t_emit+t_recv)/2
    assert (t_recv-t_emit)/2==x
    # Same events, shifted simultaneity convention t'=t+epsilon*x.
    shifted=radar_time+.2*x
    assert shifted==5.6
    # Frequency comparison including the range withheld when calibrating.
    ticks=np.arange(12,dtype=float)
    c1=3+2*ticks
    c2=7+5*ticks
    coeff=np.polyfit(c1[:6],c2[:6],1)
    predict=np.polyval(coeff,c1[6:])
    error=float(np.max(abs(predict-c2[6:])))
    drift=c2+.03*np.maximum(0,ticks-5)**2
    drift_error=float(max(abs(predict-drift[6:])))
    assert error<1e-10 and drift_error>1
    # Five equally likely causes of an empty record have the same one-symbol output.
    # If a delayed acknowledgement arrives only in the in-transit case, posterior=1 there.
    labels=['pending','in_transit','missed','impossible','erased']
    return {'empty_output_only':{'labels':labels,'uniform_best_accuracy':1/len(labels),
                                 'two_balanced_causes_best_accuracy':.5,
                                 'after_unique_delayed_ack_posterior_in_transit':1},
            'two_clock_affine':{'slope':float(coeff[0]),'offset':float(coeff[1]),
                                'holdout_max_error':error,'drift_holdout_max_error':drift_error},
            'remote_radar':{'emit':t_emit,'receive':t_recv,'reflection_radar_time':radar_time,
                            'reflection_shifted_coordinate':shifted}}

def cycles(f):
    visited=set()
    lengths=[]
    for x in range(len(f)):
        if x in visited:
            continue
        length=0
        while x not in visited:
            visited.add(x)
            length+=1
            x=f[x]
        lengths.append(length)
    return sorted(lengths)


def lump(f,project):
    fibers={}
    for i,v in enumerate(f):
        fibers.setdefault(project(i),set()).add(project(v))
    return all(len(images)==1 for images in fibers.values())


def memory():
    f=[(s+1)%18 for s in range(18)]
    phase=lambda s:s%6
    counter=Counter()
    for i,j in itertools.combinations(range(18),2):
        g=f.copy()
        g[i],g[j]=g[j],g[i]
        counter[lump(g,phase),1 in cycles(g)]+=1
    g=f.copy()
    g[0],g[-1]=g[-1],g[0]
    h=list(range(18))
    h[0],h[1]=1,0
    conjugate=[h[f[h[i]]] for i in range(18)]
    assert cycles(g)==[1,17] and [phase(g[i]) for i in (5,11,17)]==[0,0,1]
    assert cycles(conjugate)==[18] and not lump(conjugate,phase)
    assert lump(f,phase) and not lump(f,lambda x:x//6)
    # Physical write/hold/read protocol in a finite reversible model.
    def gate(e,m,action):
        recorded=m^e
        return e,recorded,action^recorded
    assert len({gate(*s) for s in itertools.product((0,1),repeat=3)})==8
    assert [gate(e,0,0)[2] for e in (0,1)]==[0,1]
    def read(m, action=0): return action^m
    assert read(0)!=read(1)
    return {'original_cycles':cycles(f),'qwen_cycles':cycles(g),
            'same_17_cycle_states':[5,11,17],'next_phases':[0,0,1],
            'conjugate_cycles':cycles(conjugate),'conjugate_lumpable':lump(conjugate,phase),
            'swaps':[{'lumpable':l,'fixed_point':p,'count':c} for (l,p),c in sorted(counter.items())],
            'causal_record_model':{'TV_do_memory':int(read(0)!=read(1)),'TV_after_reset':int(read(0)!=read(0)),
                                  'same_written_and_implanted_bit_equal_readout':True}}


def algebra():
    # Basis ordered sector then phase. Inversion is linear in this calculation.
    shift=np.roll(np.eye(6),1,axis=0)
    inv=np.eye(6)[(-np.arange(6))%6]
    X=np.array([[0,1],[1,0]])
    Y=np.array([[0,-1j],[1j,0]])
    Z=np.diag([1,-1])
    c=np.kron(X,np.eye(6))
    t=np.kron(np.eye(2),inv)
    f=np.kron(np.eye(2),shift)
    j=(f-f.T)/(2j)
    d=np.kron(Z,np.eye(6))
    basis=np.exp(-2j*np.pi*np.outer(np.arange(6),np.arange(6))/6)/np.sqrt(6)
    proj=[np.outer(v,v.conj()) for v in basis]
    dims=Counter()
    operators=[]
    for parity,pauli in [(1,np.eye(2)),(1,X),(-1,Y),(-1,Z)]:
        for k in (0,1,2,3):
            for sign in ([1] if k in (0,3) else [1,-1]):
                block=proj[k] if k in (0,3) else proj[k]+sign*proj[-k]
                op=np.kron(pauli,block)
                assert np.allclose(op,op.conj().T) and np.allclose(f@op,op@f)
                assert np.allclose(c@op@c,parity*op) and np.allclose(t@op@t,sign*op)
                operators.append(op.flatten())
                dims[parity,sign]+=1
    assert np.linalg.matrix_rank(operators)==24 and dims[-1,-1]==4
    jd=j@d
    assert np.allclose(j@d,d@j) and np.allclose(t@jd.conj()@t,jd)
    plus=np.diag([1,0]); minus=np.eye(2)-plus
    rho=(np.kron(plus,proj[1])+np.kron(minus,proj[5]))/2
    cancel=np.kron(plus,(proj[1]+proj[4])/2)
    assert not np.allclose(t@cancel@t,cancel) and not np.allclose(c@cancel@c,cancel)
    assert abs(np.trace(cancel@jd)) < 1e-12
    means=[float(np.trace(rho@op).real) for op in (j,d,jd)]
    assert np.allclose(means,[0,0,np.sqrt(3)/2])
    return {'linear_parities_C_T':{str(k):v for k,v in dims.items()},
            'antiunitary_TK_parity_Jd':1,'means_J_d_Jd_in_correlated_mixture':means}


def supports():
    pairs=[([.75,.25],[.25,.75]),([1,0],[.5,.5]),([.5,.5],[1,0])]
    out=[]
    for p,q in pairs:
        overlap=sum(qi for pi,qi in zip(p,q) if pi>0)
        kl=sum(pi*np.log(pi/qi) for pi,qi in zip(p,q) if pi and qi)
        infinite=any(pi and not qi for pi,qi in zip(p,q))
        out.append({'P':p,'Q':q,'mean_exp_minus_A':overlap,'KL':'infinity' if infinite else float(kl)})
    assert [v['mean_exp_minus_A'] for v in out]==[1,.5,1]
    return out


if __name__=='__main__':
    result={'source_replay':replay(),'geometry':geometry(),'memory':memory(),
            'register':algebra(),'path_laws':supports(),'deformations':deformations(),'clock_controls':clock_controls()}
    print(json.dumps(result,indent=2,ensure_ascii=False))
