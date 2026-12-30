"""Recompute the Transfer_2330 Memory projection using eight sign-only trees."""
import argparse
from base64 import b64decode, b64encode
import csv
from hashlib import sha256
from io import StringIO
import json
from math import isfinite
from pathlib import Path
from zipfile import ZipFile
import zlib

from rings import canon, shots, tick, name

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")
HERE = Path(__file__).resolve().parent
EXPECTED = "e5458c7d53520c69ba52e0946cb8c5e4a1bd951a6fe9114a3586060a2331311a"
ARCHIVE = "43febca4af49f866830d1e1334ec1f467a64dae2de85ed7d491af7ecb69c6130"
SWEEP = "Memory_906/sweep/"


def digest(data):
    return sha256(data).hexdigest()


def runs():
    for mesh in ("data", "fine"):
        for seed in (90600, 90601):
            for sign in (1, -1):
                yield mesh, seed, sign


def capture(path):
    """Optional recapture of the sign input from the unchanged original ZIP."""
    assert digest(path.read_bytes()) == ARCHIVE
    src = {"archive_sha256": ARCHIVE, "sources": {}, "trees": {}}
    with ZipFile(path) as f:
        for filename in ("dense.py", "rings.py", "compare.py"):
            src["sources"][SWEEP + filename] = digest(f.read(SWEEP + filename))
        for mesh, seed, sign in runs():
            prefix = f"{SWEEP}{mesh}/"
            suffix = f"{seed}_{sign}.csv"
            raw = f.read(prefix + "tree_" + suffix)
            marks = bytearray(b"." * 65536)
            for row in csv.DictReader(StringIO(raw.decode())):
                i, d = int(row["prefix"]), float(row["d"])
                assert 1 <= i < 65536 and int(row["k"]) == i.bit_length()
                assert marks[i] == 46 and isfinite(d)
                marks[i] = ord("+" if d > 0 else "-" if d < 0 else "0")
            src["trees"][prefix + "tree_" + suffix] = {
                "tree_sha256": digest(raw),
                "cases_sha256": digest(f.read(prefix + "cases_" + suffix)),
                "signs_sha256": digest(marks),
                "zlib_base64": b64encode(zlib.compress(marks, 9)).decode(),
            }
    return src


def replay(mesh, seed, s, signs):
    """Adapted from Memory_906/sweep/compare.py. No target lengths are read."""
    def path(z, j, mode):
        state, trace = 1, []
        for k in range(1, 17):
            idx = state if mode == "both" else 1 << (k-1)
            mark = signs[idx]
            read = mode != "free" and mark == ("-" if mode == "read" or s < 0 else "+")
            z, (ns, nm, events), a = tick(z, s, j, read)
            assert mark != "." or (not a and mesh == "fine" and mode == "both")
            state = 2*state + a
            trace.append((z, (ns, nm), events, a, int(read and a), idx))
        return trace

    def mask(trace, i):
        return "%04X" % sum(x[i] << k for k, x in enumerate(trace))

    body = StringIO()
    writer = csv.writer(body, lineterminator="\n")
    writer.writerow(("seed sign pattern start port writes swaps comparator word_k act_k geom_k "
                     "length_k both_length other_length sign_prefix prev_writes w_bits r_bits control_r_bits").split())
    for pattern, word, port in shots():
        a = path(word, port, "both")
        read = path(word, port, "read")
        for mode, b in (("free", path(word, port, "free")), ("read", read),
                        ("sham", read if s < 0 else path(word, port, "sham"))):
            def first(cond):
                return next((k for k, (x, y) in enumerate(zip(a, b), 1) if cond(x, y)), 0)
            wc = first(lambda x,y: x[0] != y[0] and canon(x[0]) != canon(y[0]))
            ac = first(lambda x,y: x[2] != y[2])
            gc = first(lambda x,y: x[1] != y[1])
            lc = first(lambda x,y: len(x[0]) != len(y[0]))
            assert wc == first(lambda x,y: x[4] != y[4])
            idx = a[wc-1][5] if wc else ""
            prev = idx.bit_count()-1 if wc else ""
            writer.writerow([seed, s, pattern, name(word), port, sum(x[3] for x in a),
                             sum(x[4] for x in a), mode, wc, ac, gc, lc,
                             len(a[lc-1][0]) if lc else "", len(b[lc-1][0]) if lc else "",
                             idx, prev, mask(a, 3), mask(a, 4), mask(b, 4)])
    return body.getvalue()


def rebuild(src, target):
    assert src["archive_sha256"] == ARCHIVE
    for filename in ("dense.py", "rings.py"):
        assert digest((HERE/filename).read_bytes()) == src["sources"][SWEEP + filename]
    stream = StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    cols = "seed sign pattern start port length_k both_length other_length".split()
    writer.writerow(["mesh", *cols])
    count = 0
    for mesh, seed, s in runs():
        key = f"{SWEEP}{mesh}/tree_{seed}_{s}.csv"
        entry = src["trees"][key]
        raw = zlib.decompress(b64decode(entry["zlib_base64"], validate=True))
        assert digest(raw) == entry["signs_sha256"] and len(raw) == 65536
        text = replay(mesh, seed, s, raw.decode())
        assert digest(text.encode()) == entry["cases_sha256"], key
        print(mesh, seed, s, "all comparators", entry["cases_sha256"], flush=True)
        for row in csv.DictReader(StringIO(text)):
            if row["comparator"] == "sham":
                writer.writerow([mesh] + [row[k] for k in cols])
                count += 1
    data = stream.getvalue().encode()
    assert count == 35184 and digest(data) == EXPECTED
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(data)
    print(count, "rows", EXPECTED)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("target", type=Path)
    parser.add_argument("--capture", type=Path, help="write the sign JSON from the original Memory ZIP instead of a CSV")
    args = parser.parse_args()
    if args.capture:
        args.target.write_text(json.dumps(capture(args.capture), indent=2)+"\n")
    else:
        rebuild(json.loads((HERE/"signs.json").read_text()), args.target)
