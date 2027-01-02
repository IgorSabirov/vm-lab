"""Commands for the 906.3 facade. Only this layer sees multiple trajectories."""
import json
from pathlib import Path
from .identity import VERSION, experiment_id, fingerprint


def add_options(p):
    for pair in ('rq','rd','qd'):
        p.add_argument('--k-'+pair,type=float,help='pair strength, independent of direction mask')
    p.add_argument('--reverse-d',action='store_true',help='reverse only initial D velocities (closed)')
    for opt,default in [('width',4),('probe',None),('seed',202612303),('rate',1024),('bits',46)]:
        p.add_argument('--'+opt,type=int,default=default)


def install(sub, joint):
    add_options(joint)
    joint.add_argument('--feed-site',type=int,help='separate 0-based open profile address')
    joint.add_argument('--trace',action='store_true',help='include pulse, geometry, length distribution')
    joint.add_argument('--save',type=Path,help='closed, single sign, new .npz file')
    p=sub.add_parser('joint-resume',help='continue a saved closed state without replay')
    p.add_argument('path',type=Path)
    p.add_argument('--sign',choices=('1','-1'),required=True)
    p.add_argument('--steps',type=int,default=1)
    p.add_argument('--trace',action='store_true')
    p.add_argument('--save',type=Path)
    p=sub.add_parser('joint-scan',help='closed mean-field four-mask experiment on both rays')
    add_options(p)
    for k,v in [('upper','221'),('lower','813'),('mask',511),('cut',0),('radius',2),
                ('packets',8),('bath',0),('gas',64),('site',0),('k',.5),('h',.002),
                ('steps',8),('q-wait',0),('d-wait',0)]:
        p.add_argument('--'+k,type=type(v),default=v)
    p.add_argument('--word',default='all',help='one word such as 246 or all 35')
    p.add_argument('--record',type=Path,help='new JSON file with all input histories')
    p.add_argument('--reader',help='external receiver upper colours with matching carriers')
    p.add_argument('--length',type=int,default=4)
    p=sub.add_parser('joint-replay',help='external reading of a recorded scan')
    p.add_argument('path',type=Path)
    p.add_argument('--reader')
    p.add_argument('--length',type=int,default=4)
    p=sub.add_parser('joint-admission',help='geometric opportunity on an uncut fixed-size cycle')
    p.add_argument('--upper',default='221')
    p.add_argument('--lower',default='813')
    p.add_argument('--mask',type=int,default=511)
    p.add_argument('--limit',type=int,default=50000)
    p=sub.add_parser('joint-rebuild',help='rebuild registered 906.3 tests from live states')
    p.add_argument('--out',type=Path,required=True)
    size=p.add_mutually_exclusive_group()
    size.add_argument('--quick',action='store_true')
    size.add_argument('--validation',action='store_true',help='16 conditions including new combined settings')
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--raw',action='store_true',help='save each run as joint-replay input')


def emit(row):
    print(json.dumps(row,ensure_ascii=False,allow_nan=False),flush=True)


def drive(state,params,offset,sign,steps,trace,save,source=None):
    from .geometry import events
    from .readout import lengths
    if steps<1:
        raise ValueError('positive number of steps required')
    spec=dict(model=params, offset=offset, sign=sign, steps=steps, parent=source)
    uid=experiment_id(spec)
    t=offset
    for i in range(steps):
        if trace and sign>0:
            counts=events(state.R,sign)
        state.tick(sign)
        t+=sign
        line=dict(version=VERSION, growth=params.get('growth','closed'), sign=sign,
                  step=i+1, time=t, experiment=uid, **state.observe(True))
        if trace:
            line.update(pulse=state.last_pulse, lengths=lengths(state.R),
                        events=counts if sign>0 else events(state.R,sign))
            if i==0:
                line.update(protocol=spec, fingerprint=fingerprint(),
                            pair=None if state.open else state.pair)
        emit(line)
    if save is not None:
        from . import checkpoint
        checkpoint.save(state,save,params,t)


def execute(a):
    from contextlib import closing
    opt=vars(a).copy()
    cmd=opt.pop('action')
    if cmd=='joint':
        from .joint import Joint
        for key in ('sign','growth','trace','save','steps'):
            del opt[key]
        if a.save and (a.growth!='closed' or a.sign=='both'):
            raise ValueError('--save requires --growth closed and one explicit --sign')
        if a.growth!='closed' and a.reverse_d:
            raise ValueError('--reverse-d requires --growth closed')
        for growth in (('closed','open') if a.growth=='both' else (a.growth,)):
            params=dict(opt,growth=growth)
            for s in ((1,-1) if a.sign=='both' else (int(a.sign),)):
                with closing(Joint(**params)) as state:
                    drive(state,params,0,s,a.steps,a.trace,a.save)
    elif cmd=='joint-resume':
        from . import checkpoint
        import hashlib
        source=hashlib.sha256(a.path.read_bytes()).hexdigest()
        state,params,offset=checkpoint.load(a.path)
        with closing(state):
            drive(state,params,offset,int(a.sign),a.steps,a.trace,a.save,source)
    elif cmd=='joint-admission':
        from .geometry import admission
        emit(admission(**opt))
    elif cmd=='joint-rebuild':
        from .rebuild import rebuild
        rebuild(**opt)
    elif cmd in ('joint-scan','joint-replay'):
        from . import study
        if cmd=='joint-scan':
            for key in ('length','steps','word','reader','record','q_wait','d_wait'):
                del opt[key]
            words=study.WORDS if a.word=='all' else [a.word]
            data=study.record(opt,a.steps,words,a.q_wait,a.d_wait)
            if a.record:
                study.write(a.record,data)
        else:
            data=json.loads(a.path.read_text(encoding='utf8'))
        emit(study.analyse(data,a.length,a.reader))
    else:
        raise ValueError('unknown joint command')
