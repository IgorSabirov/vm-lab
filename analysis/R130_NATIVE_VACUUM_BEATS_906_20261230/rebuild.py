"""Build all three 906 studies in fresh directories from the minimal input set."""
import argparse, csv, hashlib, json, os, shutil, subprocess, sys, tempfile, time, zipfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent
recipe = json.loads((ROOT / 'recipe.json').read_text())
packages = recipe['packages']
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def run(folder, *args, data=None, capture=False):
    result = subprocess.run(args, cwd=folder, check=True, input=data,
                            stdout=subprocess.PIPE if capture else None)
    return result.stdout

def py(folder, script, data=None):
    run(folder, sys.executable, '-B', script, data=data)

def calculate(folder):
    if folder.name == 'Native_906':
        def census():
            run(folder, 'g++', '-O3', '-std=c++17', '-fopenmp', 'native.cpp', '-o', '../native')
            return b''.join(run(folder, '../native', str(n), capture=True) for n in range(2, 9))
        with ThreadPoolExecutor(2) as pool:
            patches = pool.submit(py, folder, 'patch.py')
            scan = pool.submit(census)
            py(folder, 'control/trace.py')
            py(folder, 'tests.py')
            py(folder, 'tables.py', scan.result())
            patches.result()
    elif folder.name == 'Vacuum_906':
        for script in ('vacuum.py', 'vacuum_cross.py', 'compare.py'):
            py(folder, script)
    elif folder.name == 'Beats_906':
        for script in ('named.py', 'census.py', 'rhythm_cross/check.py', 'clocks.py', 'verify.py', 'sharp.py'):
            py(folder, script)
    else:
        raise ValueError(folder)
    py(folder, 'render.py')
    run(folder, sys.executable, '-B', 'check_manifest.py', 'verify', '.')

def package(folder, spec, target):
    with zipfile.ZipFile(target, 'x') as dst:
        for name, when in spec['zip_order']:
            entry = zipfile.ZipInfo(folder.name + '/' + name, tuple(when))
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            dst.writestr(entry, (folder/name).read_bytes(), compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    if digest(target) != spec['sha256'] or target.stat().st_size != spec['bytes']:
        raise ValueError(f"Archive mismatch {target.name}: {digest(target)}")
    print(target.name, target.stat().st_size, digest(target), flush=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    out = parser.parse_args().out.resolve()
    if not __debug__ or out.is_relative_to(ROOT) or (out.exists() and any(out.iterdir())):
        raise SystemExit('Keep assertions on and use an empty output directory outside this publication')
    out.mkdir(parents=True, exist_ok=True)
    os.environ.update(PYTHONDONTWRITEBYTECODE='1', OMP_NUM_THREADS='2')
    os.environ.pop('PYTHONOPTIMIZE', None)
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for study, spec in packages.items():
            folder = work/study
            calculated = {*spec['calculated'], 'REPORT.html'}
            inherited = spec['from_parent']
            expected = json.loads((ROOT/study/'SHA256SUMS.json').read_text())['files']
            if calculated & inherited.keys() or not (calculated | inherited.keys()) <= expected.keys():
                raise ValueError('Invalid build plan')
            start = time.monotonic()
            for name in [*expected, 'SHA256SUMS.json']:
                dst = folder/name
                dst.parent.mkdir(exist_ok=True, parents=True)
                if name in calculated:
                    continue
                if name in inherited:
                    src = ((ROOT.parent/recipe['parent_dir']) if study=='Native_906' else work)/inherited[name]
                else:
                    src = ROOT/study/name
                if name in expected and digest(src) != expected[name]['sha256']:
                    raise ValueError('Unexpected input '+name)
                shutil.copyfile(src, dst)
            print('Computing', study, len(calculated), 'outputs;', len(inherited), 'parent files', flush=True)
            calculate(folder)
            for f in sorted(calculated | inherited.keys()):
                rows.append([study,f,'calculated' if f in calculated else 'inherited',
                             (folder/f).stat().st_size,digest(folder/f)])
            print('Elapsed including manifest verification, s:', round(time.monotonic()-start,3))
            package(folder, spec, out/(study+'.zip'))
    if len(rows)!=59:
        raise ValueError('Unexpected number of restored files')
    with (out/'outputs.csv').open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow('study path role bytes sha256'.split())
        writer.writerows(rows)

if __name__ == '__main__':
    main()
