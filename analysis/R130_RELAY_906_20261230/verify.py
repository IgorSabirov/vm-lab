"""Verify the original ZIP files, unpacked data and all internal manifests."""
import argparse
import hashlib
import json
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PROFILE = "Join_906/inputs/G_profiles.csv"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def verify(restore=False):
    sums = (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines()
    archives = {name: digest for digest, name in (line.split("  ", 1) for line in sums)}
    disk = {p.relative_to(ROOT).as_posix() for p in (ROOT / "archive").glob("*.zip")}
    check(len(sums) == len(archives) == 12 and set(archives) == disk, "archive inventory")
    nfiles = nrecords = 0
    for name, digest in sorted(archives.items()):
        path = ROOT / name
        check(hashlib.sha256(path.read_bytes()).hexdigest() == digest, name)
        prefix = path.stem + "/"
        manifest = prefix + "SHA256SUMS.json"
        with zipfile.ZipFile(path) as z:
            entries = json.loads(z.read(manifest))["files"]
            expected = {prefix + rel for rel in entries} | {manifest}
            names = [i.filename for i in z.infolist() if not i.is_dir()]
            check(len(names) == len(expected) and set(names) == expected, name + " inventory")
            for member in names:
                data = z.read(member)
                if member != manifest:
                    item = entries[member[len(prefix):]]
                    check(len(data) == item["size"], member + " size")
                    check(hashlib.sha256(data).hexdigest() == item["sha256"], member + " SHA-256")
                    nrecords += 1
                file = ROOT / member
                if restore and member == PROFILE and not file.exists():
                    with file.open("xb") as out:
                        out.write(data)
                    print("Restored", member)
                check(file.is_file() and file.read_bytes() == data, member + " missing or changed")
                nfiles += 1
            actual = {p.relative_to(ROOT).as_posix() for p in (ROOT / path.stem).rglob("*")
                      if p.is_file()}
            check(actual == expected, path.stem + " extra files: " + str(sorted(actual - expected)))
            print(path.stem, len(names), "OK")
    check((nfiles, nrecords) == (1167, 1155), "unexpected totals")
    print(f"OK: {len(archives)} ZIPs, {nfiles} files, {nrecords} manifest entries")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--restore", action="store_true",
                        help="restore a missing G_profiles.csv from the checked Join_906 ZIP")
    try:
        verify(parser.parse_args().restore)
    except (OSError, ValueError, KeyError, zipfile.BadZipFile) as error:
        sys.exit(f"Verification failed: {error}")
