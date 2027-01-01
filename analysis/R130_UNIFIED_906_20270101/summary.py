"""Rebuild the four published CSV extracts and certify their source journals.

Call run(dest) after the full sweep. The original Parts tables are embedded
as compressed reference data. Optional history overrides their location.
Run 'sha256sum -c summary/generated.sha256' from dest, not dest/summary.
"""
import csv
import hashlib
import io
import json
import lzma
from pathlib import Path
from tempfile import TemporaryDirectory

from . import controls
from .external.contrast import check as check_contrast

HERE = Path(__file__).resolve().parent
TOL = 1e-10
# Preserve the original journal order. Unrelated files in dest are ignored.
JOURNALS = """
bbn11_absolute bbn11_coalitions bbn11_external bbn11_grid bbn11_grouped
bbn11_shapley bbn11_summary bbn11_terms bbn_absolute bbn_coalitions bbn_cuts
bbn_external bbn_grid bbn_grouped bbn_history bbn_lower bbn_open bbn_ranks
bbn_reference bbn_shapley bbn_summary bbn_terms bbn_yields effects_N9
effects_coalitions effects_grouped effects_orders effects_pair effects_shapley
effects_summary effects_terms expanded inert micro comparison echo probes
structural structural_phi tagged_cycle52 tagged_g3 tagged_xy timing
""".split()


def _sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _extract(source, target, predicate, expected, columns=None):
    count = 0
    with source.open(newline="", encoding="utf-8") as f, target.open(
            "w", newline="", encoding="utf-8") as g:
        reader = csv.DictReader(f)
        writer = csv.DictWriter(g, fieldnames=columns or reader.fieldnames,
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in reader:
            if predicate(row):
                writer.writerow(row)
                count += 1
    if count != expected:
        raise ValueError(f"{target.name}: expected {expected} rows, got {count}")
    return count


def _tables(dest, out):
    def pair(r):
        return (r["q"] == "3200" and r["target"] == "pair" and r["sign"] == "-1"
                and r["word"] == "B" and r["metric"] in ("D", "Y", "Li", "Neff", "units"))

    def terms(r):
        return (r["game"] == "VQmrDWRFI" and r["step"] == "9"
                and r["sign"] in ("1", "-1") and abs(float(r["length"])) > TOL)

    return {
        "bbn11_summary_pair.csv": _extract(
            dest / "bbn11_summary.csv", out / "bbn11_summary_pair.csv", pair, 10),
        "bbn11_shapley_pair.csv": _extract(
            dest / "bbn11_shapley.csv", out / "bbn11_shapley_pair.csv", pair, 110),
        "structural_phi6.csv": _extract(
            dest / "structural_phi.csv", out / "structural_phi6.csv",
            lambda r: r["step"] == "6", 132),
        "terms_N9.csv": _extract(
            dest / "effects_terms.csv", out / "terms_N9.csv", terms, 168,
            "word sign lower mask name order length".split()),
    }


def _projection(dest, history):
    import numpy as np
    import pandas as pd

    def read(path, usecols=None):
        return pd.read_csv(path, dtype={"word": str, "lower": str},
                           usecols=usecols, float_precision="round_trip")

    def compare(a, b, label):
        err = float(np.max(np.abs(a.to_numpy(dtype=float) - b.to_numpy(dtype=float))))
        if not np.isfinite(err) or err >= TOL:
            raise ValueError(f"{label}: maximum absolute difference {err}")
        return err

    # The published digest is a grid comparison. Raw discrepancies can only
    # be measured against the actual legacy tables, if supplied separately.
    result = controls.regress(dest)
    compressed = history is None
    history = HERE / "inputs" if compressed else Path(history)
    donors = json.loads((HERE / "inputs/donors.json").read_text(encoding="utf-8"))
    keys = "word sign cut lower vq wr j field".split()
    for name in ("micro.csv", "inert.csv"):
        raw = (lzma.decompress((Path(history) / (name + ".xz")).read_bytes())
               if compressed else (Path(history) / name).read_bytes())
        if hashlib.sha256(raw).hexdigest() != donors[f"Parts_906/results/{name}"]:
            raise ValueError(f"Unverified historical table {name}")
        x = read(io.BytesIO(raw)).set_index(keys, verify_integrity=True).sort_index()
        y = read(dest / name).set_index(keys, verify_integrity=True).sort_index()
        if not x.index.equals(y.index) or not x.columns.equals(y.columns):
            raise ValueError(f"Historical table keys or columns differ in {name}")
        result[name]["max_abs"] = compare(x, y, name)

    keys = "word sign lower step mask".split()
    raw = read(dest / "expanded.csv", "word sign lower cut j mask length".split())
    raw = raw.loc[(raw.cut == 0) & (raw.j < 6)].copy()
    raw["step"] = raw.j + 1
    structural = read(dest / "structural.csv", keys + ["N"])
    # The last two bits are T and S. Both must be enabled in the overlap.
    structural = structural.loc[(structural["mask"] >= 1536) & (structural.word != "221")].copy()
    structural["mask"] -= 1536
    x = raw.set_index(keys, verify_integrity=True).sort_index()["length"]
    y = structural.set_index(keys, verify_integrity=True).sort_index()["N"]
    expected = pd.MultiIndex.from_product(
        [("A", "B"), (-1, 1), ("328", "B20"), range(1, 7), range(512)], names=keys)
    if not x.index.equals(expected) or not y.index.equals(expected):
        raise ValueError("Incomplete 24,576-row structural overlap")
    result["structural_match_rows"] = len(x)
    result["structural_match_N_max_abs"] = compare(x, y, "structural length")
    return result


def run(dest, history=None):
    """Write dest/summary only after all checks pass. Return JSON-compatible checks."""
    if not __debug__:
        raise RuntimeError("Run without -O to enable the Parts checks")
    dest = Path(dest)
    hashes = {key + ".csv": _sha(dest / (key + ".csv")) for key in JOURNALS}
    if len(hashes) != 43:
        raise ValueError("Expected 43 distinct journals")
    audit = dest / "bbn_checks.json"
    if audit.exists():
        inputs = json.loads(audit.read_text(encoding="utf-8"))["input_sha256"]
        if inputs != {name: hashes[name] for name in ("micro.csv", "inert.csv", "expanded.csv")}:
            raise ValueError("R131 and the ring sweep used different inputs")
    projection = _projection(dest, history)
    contrast = check_contrast(dest)
    manifest = "".join(f"{digest}  {name}\n" for name, digest in hashes.items())
    # Byte-for-byte agreement is reported separately from the numerical tests.
    previous = HERE / "results/generated.sha256"
    same_bytes = previous.read_bytes() == manifest.encode("utf-8") if previous.exists() else None
    target = dest / "summary"
    with TemporaryDirectory(dir=dest, prefix=".summary-") as work:
        out = Path(work)
        rows = _tables(dest, out)
        (out / "generated.sha256").write_bytes(manifest.encode("utf-8"))
        for name, obj in (("contrast", contrast), ("projection", projection)):
            (out / (name + ".json")).write_text(
                json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        target.mkdir(exist_ok=True)
        for file in out.iterdir():
            file.replace(target / file.name)
    return dict(journals=len(hashes), generated_byte_match=same_bytes, rows=rows,
                history_source="embedded" if history is None else "directory",
                projection=projection, contrast=contrast)
