"""Acceptance checks on the frozen #270 evidence package."""
import argparse
import csv
import gzip
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('audit_root', type=Path)
    parser.add_argument('compare_script', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    base = args.audit_root
    ref = base/'inputs/december/ADD_C1_BLOCK_BOUND_20261211/blocks.csv'
    archive = base/'inputs/actions_44082471150.zip'
    first = base/'runs/first'
    tests = []

    def check(label, a, b, fmt, expected_code):
        p = subprocess.run([sys.executable, str(args.compare_script), str(a), str(b), '--format', fmt],
                           capture_output=True, text=True)
        result = json.loads(p.stdout)
        tests.append(dict(test=label, exit_code=p.returncode, result=result))
        assert p.returncode == expected_code, (label, p.returncode, result)
        return result

    with tempfile.TemporaryDirectory() as work:
        tmp=Path(work)
        # 16 files are studied as compressed envelopes and parsed payloads.
        for f in sorted((base/'inputs/november').glob('*.gz')):
            fmt = 'csv' if f.name.endswith('.csv.gz') else 'json'
            x=check('git vs replay '+f.name, f, first/'replayed'/f.name, fmt, 0)
            assert x['only_first_gzip_mtime_changed'] and x['decoded_equal']
        with zipfile.ZipFile(archive) as ar:
            for f in sorted((base/'inputs/november').glob('*.gz')):
                path=tmp/f.name
                path.write_bytes(ar.read('analysis/ADD_C1_SCIENCE_20261117/'+f.name))
                x=check('archive vs git '+f.name,path,f,'bytes',0)
                assert x['stored_equal'] and x['decoded_equal']
            key='ADD_C1_SCIENCE_20261117/LONG_SUMMARY.json'
            left=base/'inputs/previous_reference'/key
            right=tmp/'archive_summary.json'
            right.write_bytes(ar.read('analysis/'+key))
            x=check('historical LONG_SUMMARY',left,right,'json',1)
            fields=[d for d in x['differences'] if d['path'].endswith('/inverse_tail_status')]
            assert len(fields)==15 and all(d['reference']=={'present':False} and d['actual']['present'] for d in fields)
            assert sum(d['actual']['value'] is None for d in fields)==8
            assert sum(d['actual']['value']=='POSITIVE_INTEGER_TAIL' for d in fields)==7
        r=check('independent class table',ref,first/'short/class_rows.csv','csv',0)
        assert not r['stored_equal'] and not r['decoded_equal'] and r['differences']==[]
        with ref.open(newline='') as f:
            rows=list(csv.reader(f))
        col=rows[0].index('complete_windows')
        before=sum(int(row[col]) for row in rows[1:])
        edits=[]
        for i,row in enumerate(rows[1:],2):
            if row[0] in ('3','03'):
                value=int(row[col]); row[col]=str(value+(1 if row[0]=='3' else -1))
                edits.append({'record':i,'word':row[0],'before':value,'after':int(row[col])})
        after=sum(int(row[col]) for row in rows[1:])
        assert before==after==114376 and len(edits)==2
        changed=tmp/'synthetic_compensated.csv'
        with changed.open('w',newline='') as f:
            csv.writer(f,lineterminator='\n').writerows(rows)
        x=check('synthetic compensated change',ref,changed,'csv',1)
        assert [(d['record'],d['field']) for d in x['differences']]==[(e['record'],col+1) for e in edits]
        assert [(int(d['reference']['value']),int(d['actual']['value'])) for d in x['differences']]==[(e['before'],e['after']) for e in edits]
        a,b=tmp/'a.json',tmp/'b.json'
        a.write_text('{"value":100000000000000000000000000000000000001,"flag":true}')
        b.write_text('{"value":100000000000000000000000000000000000002,"flag":1}')
        x=check('large exact integers and boolean',a,b,'json',1)
        assert [d['path'] for d in x['differences']]==['/flag','/value']
        for label,content in [('duplicate key','{"v":1,"v":1}'),('nonfinite','{"v":NaN}')]:
            b.write_text(content)
            assert 'error' in check(label,a,b,'json',2)
        a,b=tmp/'ref.csv',tmp/'actual.csv'
        a.write_bytes(b'id,obs\r\n1,"a\r\nb"\r\n')
        b.write_bytes(b'id,obs\n1,"a\nb"\n')
        x=check('embedded newline in quoted field',a,b,'csv',1)
        assert [(d['record'],d['field']) for d in x['differences']]==[(2,2)]
        a,b=tmp/'a.csv.gz',tmp/'b.csv.gz'
        a.write_bytes(gzip.compress(b'x\n1\n',mtime=0))
        data=bytearray(a.read_bytes()); data[-8]^=0x40; b.write_bytes(data)
        assert 'error' in check('corrupt gzip CRC',a,b,'csv',2)
    # Store only reproducible path labels in the result.
    for t in tests:
        for side in ('actual','reference'):
            item=t['result'].get(side)
            if isinstance(item,dict) and 'file' in item:
                item['file']=Path(item['file']).name
    args.output.write_text(json.dumps({'cases':len(tests),'sum_before':before,'sum_after':after,
             'synthetic_edits':edits,'tests':tests},ensure_ascii=False,indent=2)+'\n')

if __name__=='__main__': main()
