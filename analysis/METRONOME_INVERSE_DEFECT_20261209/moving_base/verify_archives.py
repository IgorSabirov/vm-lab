"""Check the nine published packages and their numerical landmarks using Python 3."""
import csv
import hashlib
import io
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def rows(archive, member):
    with zipfile.ZipFile(ROOT / "archives" / archive) as package:
        with package.open(member) as raw:
            return list(csv.DictReader(io.TextIOWrapper(raw, encoding="utf-8")))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    entries = 0
    manifest = (ROOT / "SHA256SUMS").read_text().splitlines()
    archives = {p.name for p in (ROOT / "archives").glob("*.zip")}
    require(len(manifest) == len(archives) == 9, "Expected nine packages")
    for line in manifest:
        digest, name = line.split("  ", 1)
        path = ROOT / name
        archives.remove(path.name)
        require(hashlib.sha256(path.read_bytes()).hexdigest() == digest, name)
        with zipfile.ZipFile(path) as package:
            require(package.testzip() is None, name)
            entries += len(package.infolist())
            if path.name == "relay_slip_threshold.zip":
                for item in package.infolist():
                    require((ROOT / item.filename).read_bytes() == package.read(item), item.filename)

    limits = rows("relay_slip_threshold.zip", "relay_slip/data/step_check.csv")
    for phase, hold, boundary in [(0.0171474, "0", 0.0171474), (0.279799, "0", 0.0196316),
                                   (0.134647, "1", 0.0194174)]:
        row = next(r for r in limits if r["hold"] == hold and abs(float(r["phase"]) - phase) < 1e-5)
        require(float(row["no_slip"]) <= boundary <= float(row["slip"]), str(row))

    direct = rows("relay_slip_threshold.zip", "relay_slip/data/full_checks.csv")
    require(len(direct) == 12 and all(r["label"] == r["reference"] for r in direct), "Full ensemble")
    same_delay = sorted((float(r["phase"]), int(r["label"])) for r in direct if float(r["delay"]) == .018)
    require([label for _, label in same_delay] == [-1, -1, 0, 0], "1.8% phase comparison")

    finite = rows("relay_mean_field.zip", "relay_mean_field/data/finite_summary.csv")
    got = [(float(r["f"]), int(r["captures"]), int(r["starts"])) for r in finite if r["series"] == "boundary_stats"]
    require(sorted(got) == [(.676, 0, 32), (.677, 32, 32)], "Composition threshold")
    hold = rows("relay_single_return.zip", "relay_return/data/clamp.csv")
    captured = sorted((int(r["target"]), float(r["r90"])) for r in hold
                      if float(r["fraction"]) == .01 and r["cut"] == "0")
    require(captured == [(0, 10.96875), (1, 85.875)], "A/B return times")
    print(f"PASS: {len(manifest)} archives, {entries} ZIP entries, source mirror and numerical checks.")


if __name__ == "__main__":
    main()
