"""Generate the outer inventory only when preparing a new edition of the package."""
import hashlib
from pathlib import Path
import sys
if sys.argv[1:] != ['--write']:
    sys.exit('Use verify.py to audit. Pass --write only for a new edition.')
root = Path(__file__).resolve().parent
def entries():
    for path in sorted(root.rglob('*')):
        if path.is_file() and path.name!='SHA256SUMS' and '__pycache__' not in path.parts:
            yield f'{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.relative_to(root).as_posix()}\n'
(root / 'SHA256SUMS').write_text(''.join(entries()))
