"""Verify the frozen run, all target files, every class and historical JSON discrepancy."""
from pathlib import Path
import csv, gzip, hashlib, json, math, sys, zipfile

def sha(data):
    return hashlib.sha256(data).hexdigest()

def diff(ref,actual,path,diffs,ignore):
    if isinstance(ref,dict) and isinstance(actual,dict):
        for k in sorted((set(ref)|set(actual))-ignore):
            where=path+'/'+k
            if k not in ref or k not in actual:
                diffs.append(dict(path=where,kind='missing_key',in_ref=k in ref,in_run=k in actual,ref=ref.get(k),run=actual.get(k)))
            else: diff(ref[k],actual[k],where,diffs,ignore)
    elif isinstance(ref,list) and isinstance(actual,list):
        if len(ref)!=len(actual):
            diffs.append(dict(path=path,kind='length',ref=len(ref),run=len(actual)))
        for i,(a,b) in enumerate(zip(ref,actual)):diff(a,b,f'{path}/{i}',diffs,ignore)
    elif isinstance(ref,(float,int)) and isinstance(actual,(float,int)) and (isinstance(ref,float) or isinstance(actual,float)):
        if not math.isclose(ref,actual,rel_tol=1e-12,abs_tol=1e-9):
            diffs.append(dict(path=path,kind='value',ref=ref,run=actual))
    elif ref!=actual:
        diffs.append(dict(path=path,kind='value',ref=ref,run=actual))

def main(root,out,author_dir):
    origin=root/'inputs/december/ADD_C1_BLOCK_BOUND_20261211'
    data=root/'inputs/november'
    archive=root/'inputs/actions_44082471150.zip'
    api=json.loads((root/'ci.json').read_text())['archive']['artifacts'][0]
    assert len(archive.read_bytes())==api['size_in_bytes']
    assert 'sha256:'+sha(archive.read_bytes())==api['digest']
    short=json.loads((out/'short/short.json').read_text())
    pub=json.loads((origin/'check.json').read_text())
    for k,v in pub['counts'].items(): assert short['totals'][k]==v,k
    assert not short['totals'].get('violations',0)
    assert short['two_particle_final']==pub['two_particle_final_sizes']
    ours=(out/'short/class_rows.csv').read_bytes(); ref=(origin/'blocks.csv').read_bytes()
    assert ours.splitlines()==ref.splitlines() and len(ours.splitlines())==3361
    for f in ('check.json','blocks.csv','november_curves.json'):
        assert (author_dir/f).read_bytes()==(origin/f).read_bytes()
    tables=json.loads((origin/'november_curves.json').read_text())['uniform_runs']
    curves=json.loads((out/'long.json').read_text())
    assert not curves['issues']
    for spec,obs in zip(tables,curves['seeds'],strict=True):
        assert spec['seed']==obs['seed'] and (spec['n_a'],spec['n_b'])==(obs['n_a'],obs['n_b'])
        assert spec['L']==[obs['branches'][0]['final_L'],obs['min_L'],obs['branches'][1]['final_L']]
        assert spec['minimum_times']==obs['L_min_times']==obs['S_min_times']==[0]
    files=[];diffs=[];all_fields=[];replay_differences=[]
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        sums=z.read('MANIFEST.sha256').decode().splitlines()
        members={k for k in z.namelist() if not k.endswith('/')}
        assert len(members)==len([k for k in z.namelist() if not k.endswith('/')])
        paths=set()
        for row in sums:
            hash_,key=row.split('  ',1); assert sha(z.read(key))==hash_; paths.add(key)
        assert paths==members-{'MANIFEST.sha256'} and len(paths)==len(sums)
        old=json.loads(z.read('COMPARISON.json'))
        for key in old['json_files']:
            refj=json.loads((root/'inputs/previous_reference'/key).read_bytes())
            actual=json.loads(z.read('analysis/'+key))
            diff(refj,actual,key,diffs,set(old['ignored_metadata_keys']))
            diff(refj,actual,key,all_fields,set())
        assert sorted(x['path'] for x in diffs)==sorted(x['path'] for x in old['differences'])
        external_hashes=json.loads((root/'inputs/previous_reference/RAW_DECODED_SHA256.json').read_bytes())
        assert set(external_hashes)=={row['path'] for row in old['raw_files']}
        for row in old['raw_files']:
            key=row['path']; payload=z.read('analysis/ADD_C1_SCIENCE_20261117/'+key)
            if key.endswith('.gz'): payload=gzip.decompress(payload)
            assert sha(payload)==row['expected_decoded_sha256']==row['actual_decoded_sha256']==external_hashes[key]['sha256_decoded']
        for f in sorted(data.glob('*.gz')):
            name=f.name; pinned=f.read_bytes(); historical=z.read('analysis/ADD_C1_SCIENCE_20261117/'+name)
            local=(out/'replayed'/name).read_bytes()
            p,h,r=[gzip.decompress(x) for x in (pinned,historical,local)]
            same_limit=next(x for x in tables if str(x['seed']) in name)
            if name.endswith('.csv.gz'):
                direction='backward' if 'backward' in name else 'forward'
                assert sha(h)==same_limit['uncompressed_csv_sha256'][direction]
            item=dict(file=name,git_gz=sha(pinned),archive_gz=sha(historical),replay_gz=sha(local),
                      git_content=sha(p),archive_content=sha(h),replay_content=sha(r),
                      git_archive_gz_equal=pinned==historical,git_archive_content_equal=p==h,
                      archive_replay_gz_equal=historical==local,archive_replay_content_equal=h==r,
                      archive_replay_gz_equal_ignoring_mtime=historical[:4]==local[:4] and historical[8:]==local[8:])
            files.append(item)
            if p!=h or h!=r:replay_differences.append(name)
    with (out/'file_comparison.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=files[0].keys()); writer.writeheader(); writer.writerows(files)
    (out/'historical_differences.json').write_text(json.dumps({'historical_contract':diffs,
                'with_runtime_metadata_at_same_tolerances':all_fields,'ignored_keys_in_historical_contract':old['ignored_metadata_keys']},indent=2)+'\n')
    summary=dict(archive_sha256=sha(archive.read_bytes()),members_verified=len(sums),
         archived_comparison=old['status'],old_checked_raw=len(old['raw_files']),old_checked_json=len(old['json_files']),
         old_scientific_schema_differences=len(diffs),including_runtime_differences=len(all_fields),
         archived_vs_git_gzip_exact=sum(f['git_archive_gz_equal'] for f in files),
         replay_gzip_exact=sum(f['archive_replay_gz_equal'] for f in files),
         replay_decoded_equal=sum(f['archive_replay_content_equal'] for f in files),
         replay_or_origin_content_discrepancies=replay_differences,independent_class_table_byte_equal=ours==ref,
         independent_class_table_all_values_equal=True)
    (out/'comparison.json').write_text(json.dumps(summary,indent=2)+'\n')
    if replay_differences: raise SystemExit(1)
if __name__=='__main__':main(*[Path(arg) for arg in sys.argv[1:]])
