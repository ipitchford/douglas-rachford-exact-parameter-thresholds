"""Regenerate into a fresh directory, or verify the distributed certificate set."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
import mpmath
import sympy
import crosscheck
import derive
import replay
import rational_example

HERE = Path(__file__).resolve().parent
CERTS = HERE / "certificates"
PAPER = HERE.parent.parent / "paper" / "drparams.tex"
FILES = tuple(name + ".json" for name in derive.NAMES)


def scalar(obj):
    if isinstance(obj, sympy.Integer):
        return int(obj)
    if isinstance(obj, sympy.Rational):
        return str(obj)
    raise TypeError(type(obj))


def encode(data):
    return (
        json.dumps(data, sort_keys=True, indent=2, default=scalar, allow_nan=False) + "\n"
    ).encode("ascii")


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def sums(blobs):
    return "".join(f"{digest(blobs[f])}  certificates/{f}\n" for f in sorted(FILES)).encode("ascii")


def rebuild():
    return {name + ".json": encode(obj) for name, obj in derive.derive().items()}


def check_bytes(blobs, manifest, expected):
    replay.need(set(blobs) == set(FILES), "certificate inventory")
    replay.need(sums(blobs) == manifest, "checksum list")
    data = {name: json.loads(blobs[name + ".json"]) for name in derive.NAMES}
    replay.check(data)
    for key in FILES:
        replay.need(blobs[key] == expected[key], "derivation mismatch " + key)


def emit(folder):
    blobs = rebuild()
    replay.check({key: json.loads(blobs[key + ".json"]) for key in derive.NAMES})
    folder.mkdir(exist_ok=False)
    certs = folder / "certificates"
    certs.mkdir()
    for name, raw in blobs.items():
        (certs / name).write_bytes(raw)
    (folder / "SHA256SUMS").write_bytes(sums(blobs))
    print("Wrote", len(blobs), "certificates in", folder)


def controls(clean):
    # Change the defining formulas, checking both rejection and location.
    for name, label in dict(
        polynomial="elimination",
        multiplier="two-step square",
        witness="witness equality at endpoint",
        base="base coefficient cover",
        weight="weight m=4",
        prefix="block m=5",
        tail="tail minor",
    ).items():
        try:
            derive.derive(name)
        except derive.Failure as exc:
            if not str(exc).startswith(label):
                raise
            print("REJECTED", name, exc, flush=True)
        else:
            raise ValueError("accepted damaged formula " + name)
    # Tamper with parsed file data and recompute the manifest. Match the
    # intended error rather than accepting a missing file or parser failure.
    cases = [
        ("root", ["mod11", "residues", 3, 0], "Frobenius residue"),
        ("two", ["gram", 0, 0, 0, 0], "derivation mismatch two.json"),
        ("witness", ["signs", "g1", "transformed_n", 0], "interval transform"),
        ("local", ["terms", "Q", 0, -1, 0, -1], "local expansion"),
        ("blocks", ["2", "controls", "C", "pivots", 0], "block pivots"),
        ("tail", ["1", "shifted_minors", 0, 0], "tail determinant"),
        ("base", ["n2/S", "boxes", 1, "faces", -1, -1], "base faces"),
    ]
    for name, keys, label in cases:
        altered = clean.copy()
        target = name + ".json"
        obj = row = json.loads(clean[target])
        for key in keys[:-1]:
            row = row[key]
        row[keys[-1]] = 1 if row[keys[-1]] != 1 else 2
        altered[target] = encode(obj)
        try:
            check_bytes(altered, sums(altered), clean)
        except ValueError as exc:
            if str(exc) != label:
                raise
            print("REJECTED", target, exc, flush=True)
        else:
            raise ValueError("accepted altered file " + target)


def check_tables(paper, data):
    """Compare the printed starting coefficients and all ten determinant rows."""
    from fractions import Fraction as Q

    def rows(name):
        body = paper.split("% BEGIN " + name + " INPUT\n")[1].split("% END " + name + " INPUT")[0]
        for line in body.splitlines():
            if "&" in line:
                yield [
                    s.replace("$", "").strip()
                    for s in line.split(r"\\")[0].replace(r"\quad", "").split("&")
                ]

    block = list(rows("BLOCK"))[1:]
    replay.need(len(block) == 4, "printed block count")
    for m, (index, *columns) in enumerate(block, 2):
        replay.need(int(index) == m, "printed block order")
        for values, expected in zip(columns, derive.TABLE[m], strict=True):
            actual = [0] * len(expected) if values == "---" else [Q(c) for c in values.split(",")]
            replay.need(actual == list(map(Q, expected)), "printed block coefficients")
    tables = {}
    edge = None
    for left, j, d, part in rows("MINOR"):
        if left:
            edge = left
        if j:
            key = (edge, int(j))
            den = int(d)
            replay.need(key not in tables and den > 0, "printed minor labels")
            tables[key] = []
        tables[key].extend(Q(int(c), den) for c in part.rstrip(",").split(","))
    replay.need(
        tables
        == {
            (edge, i): replay.numbers(coeffs)
            for edge in ("1", "7/5")
            for i, coeffs in enumerate(data[edge]["shifted_minors"], 1)
        },
        "printed minor coefficients",
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["quick", "full", "emit"])
    parser.add_argument("destination", nargs="?", type=Path)
    args = parser.parse_args()
    if (args.mode == "emit") != (args.destination is not None):
        parser.error("only emit requires a fresh output directory")
    print(
        "Python",
        sys.version.split()[0],
        "SymPy",
        sympy.__version__,
        "mpmath",
        mpmath.__version__,
        "optimization",
        sys.flags.optimize,
        flush=True,
    )
    if args.mode == "emit":
        emit(args.destination)
        return
    blobs = {f.name: f.read_bytes() for f in CERTS.glob("*.json")}
    manifest = (HERE / "SHA256SUMS").read_bytes()
    expected = rebuild()
    check_bytes(blobs, manifest, expected)
    print("PASS  all seven files, exact derivation and rational replay", flush=True)
    paper = PAPER.read_text(encoding="utf-8")
    for f in FILES:
        line = r"\cert{" + f + "}{" + digest(blobs[f]) + "}"
        replay.need(paper.count(line) == 1, "paper digest " + f)
    check_tables(paper, json.loads(blobs["tail.json"]))
    print("PASS  paper digests, printed block inputs and ten minor lists")
    rational_example.main()
    if args.mode == "full":
        crosscheck.check({k: json.loads(blobs[k + ".json"]) for k in derive.NAMES}, paper)
        controls(blobs)
    print("PASS", args.mode)


if __name__ == "__main__":
    start = time.monotonic()
    try:
        main()
    except (derive.Failure, ValueError, OSError, TypeError, KeyError, IndexError) as exc:
        sys.exit("FAIL " + str(exc))
    print(f"elapsed {time.monotonic() - start:.3f} s")
