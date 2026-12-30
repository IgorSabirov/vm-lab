"""Restore verified GitHub Actions archives into the compact checkout, without overwriting inputs."""
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import argparse
import json

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    archives = json.loads((ROOT / "lineage.json").read_text(encoding="utf-8"))["archives"]
    for name in ("Kiss_906", "Model_906", "Rhythm_906", "Signal_906"):
        archive = args.directory / (name + ".zip")
        data = archive.read_bytes()
        if sha256(data).hexdigest() != archives[name]["sha256"]:
            raise SystemExit(f"Unrecognized archive {name}")
        expected = json.loads((ROOT / name / "SHA256SUMS.json").read_text(encoding="utf-8"))["files"]
        names = {name + "/" + k for k in [*expected, "SHA256SUMS.json"]}
        with ZipFile(archive) as z:
            if len(z.namelist()) != len(names) or set(z.namelist()) != names:
                raise SystemExit(f"Unexpected members in {name}")
            new = 0
            for key in sorted(names):
                path = ROOT / key
                if not path.resolve().is_relative_to(ROOT / name) or path.is_symlink():
                    raise SystemExit(f"Invalid destination {key}")
                payload = z.read(key)
                if path.exists():
                    if path.read_bytes() != payload:
                        raise SystemExit(f"Existing input differs: {key}")
                else:
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_bytes(payload)
                    new += 1
        target = ROOT / "archive" / archive.name
        target.parent.mkdir(exist_ok=True)
        if target.exists() and target.read_bytes() != data:
            raise SystemExit(f"Archive already present with different content: {name}")
        target.write_bytes(data)
        print(name, len(names), "checked,", new, "restored,", sha256(data).hexdigest())


if __name__ == "__main__":
    main()
