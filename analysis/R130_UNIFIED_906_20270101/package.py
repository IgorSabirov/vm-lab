"""Build the verified portable kit without walking other projects or user output."""
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

from .external import stage

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
LIST = HERE / "KIT.sha256"


def safe_name(name):
    p = PurePosixPath(name)
    if p.is_absolute() or ".." in p.parts or "\\" in name or p.as_posix() != name:
        raise ValueError(f"Bad kit member {name!r}")
    return name


def verified_files():
    items = {}
    manifest = LIST.read_bytes()
    rel = HERE.relative_to(PROJECT).as_posix() + "/"
    for line in manifest.decode("utf8").splitlines():
        digest, name = line.split("  ", 1)
        if name not in ("hybrid906.py", ".github/workflows/unified-906.yml") and not name.startswith(rel):
            raise ValueError(f"Unexpected project file {name}")
        p = PROJECT / safe_name(name)
        if p.resolve() != p or name in items:
            raise ValueError(f"Duplicate or linked source {name}")
        raw = p.read_bytes()
        if sha256(raw).hexdigest() != digest:
            raise ValueError(f"Changed kit member {name}")
        items[name] = raw
    items[rel + LIST.name] = manifest
    spec = json.loads(items[rel + "external/sources.json"])
    with TemporaryDirectory(prefix="kit906-") as work:
        base = Path(work)
        stage(base)
        for file in spec["files"]:
            name = safe_name(spec["path"] + "/" + file)
            items[name] = (base / file).read_bytes()
    return items


def pack(target):
    files = verified_files()
    checks = "".join(f"{sha256(files[k]).hexdigest()}  {k}\n" for k in sorted(files))
    files["SHA256SUMS"] = checks.encode("utf8")
    target = Path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    # Exclusive creation prevents accidentally replacing an earlier backup.
    with ZipFile(target, "x") as archive:
        for name in sorted(files):
            record = ZipInfo(name, date_time=(2027, 1, 1, 0, 0, 0))
            record.create_system = 3
            record.external_attr = 0o100644 << 16
            archive.writestr(record, files[name], compress_type=ZIP_DEFLATED, compresslevel=9)
    with ZipFile(target) as archive:
        if sorted(archive.namelist()) != sorted(files) or any(
                archive.read(k) != raw for k, raw in files.items()):
            raise IOError("Archive verification failed")
    return {"archive": str(target), "files": len(files), "sha256": sha256(target.read_bytes()).hexdigest()}
