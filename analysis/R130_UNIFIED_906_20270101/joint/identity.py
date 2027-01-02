"""Content identifiers for the executable and for one preparation and protocol."""
import hashlib
import json
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parents[1]
VERSION = "906.3"


def sources():
    """Runtime inputs in stable order. No user output directories or stored reports."""
    files = [PROJECT / 'hybrid906.py', ROOT / 'requirements.txt']
    for folder in (ROOT, ROOT / "joint"):
        files.extend(p for p in folder.iterdir() if p.is_file()
                     and p.suffix in (".py", ".cpp", ".hpp")
                     and not p.name.startswith("test_"))
    files.extend(ROOT / "joint" / name for name in ("seed.csv", "grown.csv"))
    return sorted(files)


@lru_cache(maxsize=1)
def fingerprint():
    digest = hashlib.sha256()
    for path in sources():
        digest.update(path.relative_to(PROJECT).as_posix().encode() + b'\0')
        digest.update(hashlib.sha256(path.read_bytes()).digest())
    return digest.hexdigest()


def experiment_id(params):
    raw = json.dumps(dict(code=fingerprint(), params=params), sort_keys=True,
                     allow_nan=False, separators=(',', ':')).encode()
    return hashlib.sha256(raw).hexdigest()
