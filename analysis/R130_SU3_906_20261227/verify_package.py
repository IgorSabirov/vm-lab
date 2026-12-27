"""Offline check of the archive, original content and publication. Python >=3.10."""
from pathlib import Path
import hashlib, json, re, zipfile

root = Path(__file__).resolve().parent
assert __debug__, "use python3 without -O"
info = json.loads((root / 'SOURCES.json').read_text(encoding='utf8'))
meta = info['archive']
archive = root / meta['path']
assert archive.stat().st_size == meta['bytes']
assert hashlib.sha256(archive.read_bytes()).hexdigest() == meta['sha256']
with zipfile.ZipFile(archive) as z:
    files = {p.relative_to(root).as_posix() for p in (root/'SU3_906').rglob('*') if p.is_file()}
    assert len(z.namelist()) == len(files) == meta['unpacked_files'] == 45
    assert set(z.namelist()) == files
    for f in files:
        assert z.read(f) == (root / f).read_bytes(), f
print('ZIP and unpacked files match:',len(files))
for directory in (root / 'SU3_906',root):
    lines = (directory/'SHA256SUMS').read_text().splitlines()
    for line in lines:
        sha, name = line.split('  ',1)
        assert hashlib.sha256((directory/name).read_bytes()).hexdigest()==sha,name
    print('Manifest entries verified:',len(lines))
for file in root.rglob('*.md'):
    for url in re.findall(r'\]\(([^)\s]+)\)',file.read_text(encoding='utf8')):
        if not url.startswith('https:'):
            assert (file.parent / url.split('#')[0]).exists(),(file,url)
links=(root/'LINEAGE.md').read_text(encoding='utf8')
for item in info['sources']:
    assert item['url'] in links and item['commit'] in item['url']
    assert (root/item['evidence']).is_file()
    assert re.fullmatch('[0-9a-f]{40}',item['blob'])
print('Local links and source map entries verified:',len(info['sources']))
