"""Event-driven three-process witness. No global phase variable in the rule."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json


def moves(bits, cut=None):
    # Event i reads its predecessor, writes only its own output, and becomes disabled.
    choices = []
    for i in range(3):
        source = bits[(i-1)%3]
        if cut is not None and cut[0] == i:
            source = cut[1]
        target = source ^ (i == 0)
        if target != bits[i]:
            value = list(bits)
            value[i] = target
            choices.append((i,tuple(value)))
    return choices


def walk(start, step):
    trace = []
    state = start
    while state not in trace:
        trace.append(state)
        _,state = step(state)
    assert state == start
    return trace


def longest_to_rest(state,cut,seen=()):
    assert state not in seen
    return max((1+longest_to_rest(v,cut,seen+(state,)) for _,v in moves(state,cut)),default=0)


def feedback(state):
    bits,memory,ack = state
    [(i,updated)] = moves(bits)
    rising = i == 2 and updated[i] == 1
    if rising and memory and not ack:
        return 'ack', (bits,memory,1)
    return f'{i}:{updated[i]}', (updated,memory^rising,0)


def ring():
    states = list(product((0,1),repeat=3))
    trajectory = walk((0,0,0), lambda s:moves(s)[0])
    assert len(trajectory)==6
    other = [s for s in states if s not in trajectory]
    assert all(len(moves(s))==3 and all(v in trajectory for _,v in moves(s)) for s in other)
    assert all(v[i] != s[i] and all(j!=i for j,_ in moves(v))
               for s in trajectory for i,v in moves(s))
    assert all(len({tuple(s[i] for i in subset) for s in trajectory})<6
               for subset in ((0,1),(0,2),(1,2)))
    quench = []
    for i,value in product(range(3),range(2)):
        cut=(i,value)
        fixed=[s for s in states if not moves(s,cut)]
        assert len(fixed)==1
        quench.append({'edge_into':i,'clamped_value':value,'fixed':fixed[0],
                       'worst_events_to_rest':max(longest_to_rest(s,cut) for s in states)})
    history=walk(((0,0,0),0,0),feedback)
    assert len(history)==13
    witness=((1,1,0),0,0)
    alt=(witness[0],1,0)
    assert witness in history and alt in history
    assert feedback(witness)[0]=='2:1' and feedback(alt)[0]=='ack'
    # Open-loop playback with intervention-independent phase index; set x1=0 in 110.
    # Closed circuit now repairs x1; the independent script still emits the planned rise of x2.
    assert moves((1,0,0))==[(1,(1,1,0))]
    assert moves((1,1,0))==[(2,(1,1,1))]
    return {'cycle':trajectory,'event_sequence':[moves(s)[0][0] for s in trajectory],
            'transients':other,'cuts':quench,'feedback_cycle_length':len(history),
            'feedback_event_word':[feedback(s)[0] for s in history],
            'fixed_fast_reading':witness[0],'next_actions':[feedback(witness)[0],feedback(alt)[0]],
            'TV_memory':1,'TV_after_same_reset':0,'off_cycle_intervention':'110 -> 100: repair x1 vs scripted x2',
            'sites_accessible_patterns':[len({s[i] for s in trajectory}) for i in range(3)]}


def dated_events(delays,deadline):
    # Each oscillator schedules its next enabled local transition using its own delay.
    bits=(0,0,0)
    now=Q(0)
    events=[]
    while True:
        [(i,updated)]=moves(bits)
        now+=delays[i]
        if now>deadline:break
        if i==2 and updated[i]==0:
            events.append(now)
        bits=updated
    return events


def interval():
    a=(Q(1,2),)*3
    b=(Q(1),Q(1,2),Q(1))
    A=dated_events(a,30)
    B=dated_events(b,30)
    assert A[0]==3 and B[0]==5 and sorted(set(A)&set(B))==[15,30]
    # Freeze the initial 15-unit calibration; double one delay for the second oscillator.
    drift=dated_events((Q(2),b[1],b[2]),15)
    assert len(drift)==2 and len(dated_events(b,15))==3
    return {'A_rounds':list(map(str,A)), 'B_rounds':list(map(str,B)),
            'synchronised_coincidences':list(map(str,sorted(set(A)&set(B)))),
            'calibration_at_15_counts':[5,3],'holdout_next_15_counts':[5,3],
            'holdout_changed_B_delay':[5,len(drift)],'reference':'assigned rational local latencies in one unit'}


def memory():
    # W is a second witness written by the event; the bypass prepares E,M,A to match.
    def form(event,m,a,w):return (event,m^event,a,w^event)
    live=form(1,0,0,0)
    bypass=(1,1,0,0)
    assert live[:3]==bypass[:3] and live[-1]!=bypass[-1]
    assert len({form(*v) for v in product((0,1),repeat=4)})==16
    def future(s,read_w):
        e,m,a,w=s
        return a^m^(w if read_w else 0)
    assert future(live,False)==future(bypass,False)
    assert future(live,True)!=future(bypass,True)
    copied=tuple(bypass[:3])+(1,)
    assert live==copied
    # Same system marginal, even the same environment marginal. XOR reveals their correlation.
    correlated=[(0,0),(1,1)]
    opposite=[(0,1),(1,0)]
    assert all(Counter(s[k] for s in correlated)==Counter(s[k] for s in opposite) for k in (0,1))
    assert {s^e for s,e in correlated}=={0} and {s^e for s,e in opposite}=={1}
    return {'formed':live,'bypass':bypass,'TV_without_W':0,'TV_read_W':1,'TV_copy_W_also':0,
            'same_marginals_opposite_correlation_TV_after_XOR':1}


if __name__=='__main__':
    print(json.dumps({'ring':ring(),'duration':interval(),'provenance':memory()},indent=2))
