"""Offline archive, provenance, cross-package and numerical checks (stdlib)."""
from collections import Counter
from fractions import Fraction
from hashlib import sha1, sha256
from pathlib import Path
from zipfile import ZipFile
import argparse, csv, json, subprocess

here = Path(__file__).resolve().parent


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(path):
    return json.loads((here / path).read_bytes())


def records(path):
    with (here / path).open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f))


def blob(data):
    return sha1(b'blob ' + str(len(data)).encode() + b'\0' + data).hexdigest()


def archives():
    sums = {k: h for h, k in (line.split() for line in
            (here / 'SHA256SUMS').read_text().splitlines())}
    check(set(sums) == {'archive/Gen_906.zip', 'archive/Corr_906.zip'}, 'ZIP list')
    for path, digest in sums.items():
        file = here / path
        check(sha256(file.read_bytes()).hexdigest() == digest, path)
        root = here / file.stem
        manifest = read(file.stem + '/SHA256SUMS.json')['files']
        names = set(manifest) | {'SHA256SUMS.json'}
        check(len(names) == {'Gen_906': 160, 'Corr_906': 145}[file.stem], file.stem)
        check({p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file()}
              == names, 'missing or additional files in ' + file.stem)
        with ZipFile(file) as z:
            check(sorted(z.namelist()) == sorted(file.stem + '/' + n for n in names), path)
            for name in names:
                f = root / name
                data = z.read(file.stem + '/' + name)
                check(not f.is_symlink() and f.read_bytes() == data, str(f))
                if name in manifest:
                    row = manifest[name]
                    check(len(data) == row['size'] and sha256(data).hexdigest()
                          == row['sha256'], name)
        print(file.name, len(names), 'files,', len(manifest), 'manifest entries OK')
    return sums


def lineage(sums, use_git):
    x = read('lineage.json')
    g = read('Gen_906/sources.json')
    c = read('Corr_906/sources.json')
    check(len(g['Q7_inputs']) == 26 and len(c['inputs']) == 5, 'input counts')
    for path, r in g['Q7_inputs'].items():
        data = (here / 'Gen_906' / path).read_bytes()
        check(len(data) == r['bytes'] and sha256(data).hexdigest() == r['sha256'], path)
    check(c['previous'] == 'Gen_906.zip' and sums['archive/' + c['previous']]
          == c['sha256'], 'Gen to Corr')
    for path, r in c['inputs'].items():
        data = (here / 'Corr_906' / path).read_bytes()
        check(r['previous_paths'] and sha256(data).hexdigest() == r['sha256']
              and all((here / p).read_bytes() == data for p in r['previous_paths']), path)
    check(len(x['identical_files']) == 8, 'Git identity count')
    for row in x['identical_files']:
        data = (here / row['local']).read_bytes()
        check(blob(data) == row['git_blob'] and sha256(data).hexdigest() == row['sha256'],
              row['local'])
    for r in x['source_archives']:
        check(g['archives'][Path(r['path']).name]['sha256'] == r['sha256'], r['path'])
    for row in x['relations']:
        check(row['locator'].split('#')[0] in x['base_documents'], row['target'])
        for p in row['files']:
            check((here / p).is_file(), p)
    print('26 Q7 inputs, 5 transfers, 8 Git identities, 2 source archive records,',
          len(x['relations']), 'links OK')
    if use_git:
        def base(path):
            return subprocess.check_output(['git', 'cat-file', 'blob',
                                            x['base_commit'] + ':' + path], cwd=here)
        for path, oid in x['base_documents'].items():
            check(blob(base(path)) == oid, path)
        for r in x['identical_files'] + x['source_archives']:
            if r['commit'] == x['base_commit'] and r['repository'] == x['repository']:
                check(blob(base(r['path'])) == r['git_blob'], r['path'])
        for row in x['relations']:
            path, anchor = row['locator'].split('#')
            check(('id="' + anchor + '"').encode() in base(path), row['locator'])
        print('Base commit and anchors OK')


def results():
    rows = records('Gen_906/ring/results/global.csv')
    for (s, pat), expected in {
        ('7BC','pppppp'):16, ('7BC','pmpmpm'):10,
        ('46980','pppppp'):14, ('46980','pmpmpm'):9}.items():
        a = [r for r in rows if (r['support'], r['pattern'], r['epsilon']) == (s, pat, '0')]
        check({r['sign'] for r in a} == {'1', '-1'} and
              all(Fraction(r['p_active']) == Fraction(expected, 243) for r in a), (s, pat))
    first = records('Corr_906/ring/results/first.csv')
    check({(r['pattern'],int(r['sign'])):int(r['connected_6']) for r in first}
          == {('7BC',1):1,('7BC',-1):3,('46980',1):2,('46980',-1):3}, 'first tick')
    full = records('Corr_906/local/results/full.csv')
    check(Counter(r['c_first'] for r in full) == {'7':1112, '8':664, '':674}, 'orders')
    check(all(all(Fraction(r['c'+str(j)]) == 0 for j in range(7)) for r in full), 'low orders')
    check({r['start']:r['c7'] for r in full if r['lower']=='246' and r['raise']=='357'
           and r['start'] in ('246','357')} == {'246':'253/192','357':'-253/192'}, 'signs')
    c = records('Corr_906/local/results/classify5.csv')
    check(sum(abs(float(r['t'])) <= .75 and r['n_both']=='35' for r in c) == 16,
          'early classification')
    check(sum(abs(float(r['t'])) == .875 and r['n_both']=='24' for r in c) == 2,
          'later classification')
    print('Gen and Corr results in the overview OK')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base-git', action='store_true', help='also read parent Git objects')
    lineage(archives(), parser.parse_args().base_git)
    results()
