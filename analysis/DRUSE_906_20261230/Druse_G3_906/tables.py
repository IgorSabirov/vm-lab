"""Check published observations from CSV/JSON only. No force calculation."""
from pathlib import Path
import csv
import json

D = Path(__file__).resolve().parent / 'g3'

def rows(path):
    with (D / (path + '.csv')).open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))

def values(row, keys):
    return tuple(int(row[k]) for k in keys.split())

def main():
    if not __debug__:
        raise RuntimeError('Enable assertions, remove -O')
    pieces = {r['tag']: r for r in rows('data/all_breaks')}
    assert len(pieces) == 112
    for p in pieces.values():
        n, seed, g1, g2 = values(p, 'n seed g1 g2')
        assert seed == 0 and n == g1 + g2
    chips = {r['tag']: r for r in rows('data/chips')}
    assert set(chips) == {t for t, p in pieces.items() if int(p['n']) >= 40}
    base = 'raw-042-010-'
    trials = rows('data/trials')
    assert len(trials) == 56 and len(rows('data/blanks')) == 4
    runs = {(r['tag'],r['key']):r for r in trials}
    assert len(runs) == len(trials)
    for r in trials:
        n, body, old, fresh, cluster, passed = values(r, 'n body old_in fresh linkcluster positive')
        assert n == int(chips[r['tag']]['n']) and body == old + fresh and old <= n
        assert passed == int(cluster >= 3 and max(float(r['first']), float(r['second'])) < .35)
        assert all(n <= int(i) < n + 950 for i in r['ids'].split())
    for keys, totals in [(range(4), (6,1,3)),(range(10,14),(7,1,5))]:
        sel = [runs[base+sign, str(k)] for k in keys for sign in 'pm']
        assert (sum(int(r['positive']) for r in sel),
                sum(int(r['registered']) == 0 for r in sel),
                sum(int(r['positive']) and int(r['deepcluster'])>=3 for r in sel)) == totals
    for sign, spec, count in [('p',(515,135,380,0,0,5),(1456,13,7)),('m',(526,140,386,0,0,5),(1473,17,9))]:
        t = base + sign
        assert values(chips[t], 'n g1 g2 seed orig9 sameFresh') == spec
        assert values(runs[t,'2'], 'body linkcluster deepcluster') == count
        trace = rows('data/time_'+t+'_2')
        assert len(trace) == 317 and all(int(r['edges'])==60 for r in trace if r['stage']=='growth')
    assert len(rows('data/cold')) == 59 and not any(int(r['retained']) for r in rows('data/cold'))
    fine = rows('ancestor/fine')
    assert sum(int(r['orig_count'])>0 and int(r['next_count'])>0 for r in fine)==6
    assert values(fine[-1], 'root_FCC next_count next_cluster next_deep_linked') == (7,33,7,2)
    assert abs(float(fine[-1]['shift_root_lo']) - .620) < .001
    for packet in ['rev/packet','rev/packet2']:
        summary=json.loads((D/packet/'summary.json').read_text())
        decoded=json.loads((D/packet/'decoded.json').read_text())
        assert all(decoded[k] == summary[k] for k in ['g2','bath'])
        assert summary['growth']['checks'] + summary['fracture']['checks'] == 317
        assert len(rows(packet+'/errors')) == 315
        ctl = rows(packet+'/controls')
        for r in rows(packet+'/thresholds'):
            first = next((s['t_back'] for s in ctl if s['stage']==r['stage'] and s['control']==r['control']
                          and float(s['rms_x'])>float(r['threshold'])), '')
            assert first == r['t_first_over']
    print('G3 tables verified: 112 breakups, 56 seeded runs, 6/8 primary, 7/8 supplementary, reverse summaries 0 and 2')

if __name__ == '__main__':
    main()
