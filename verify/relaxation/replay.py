"""Read certificates as data, with standard-library rational arithmetic only."""

from fractions import Fraction as Q
from itertools import product
from math import comb


def need(test, msg):
    if not test:
        raise ValueError(msg)


def numbers(seq):
    return list(map(Q, seq))


def val(coeff, x):
    out = Q(0)
    for c in reversed(coeff):
        out = x * out + Q(c)
    return out


def transformed(i, d, a, b):
    # Coefficient list of (a+b*t)^i (1+t)^(d-i) by repeated multiplication.
    result = [Q(1)]
    for j in range(d if b is not None else i):
        left, r = (a, 1 if b is None else b) if j < i else (1, 1)
        result = [left * x + r * y for x, y in zip(result + [0], [0] + result)]
    return result


def signs(obj):
    if isinstance(obj, dict):
        if "strict" in obj:
            a, b = numbers(obj["interval"])
            need(a < b, "interval")
            for key in ("numerator", "denominator"):
                c = numbers(obj[key])
                d = len(c) - 1
                out = [Q(0)] * (d + 1)
                for i, z in enumerate(c):
                    for j, t in enumerate(transformed(i, d, a, b)):
                        out[j] += z * t
                need(out == numbers(obj["transformed_" + key[0]]), "interval transform")
                need(min(out) >= 0, "interval coefficient")
                if key == "denominator" or obj["strict"]:
                    need(min(out[0], out[-1]) > 0, "interval boundary")
        else:
            for part in obj.values():
                signs(part)
    elif isinstance(obj, list):
        for part in obj:
            signs(part)


def trim(p):
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def plus(a, b):
    t = [0] * max(len(a), len(b))
    for v in (a, b):
        for i, z in enumerate(v):
            t[i] = (t[i] + z) % 11
    return trim(t)


def times(a, b):
    t = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            t[i + j] = (t[i + j] + u * v) % 11
    return trim(t)


def root(data):
    (a, p, left), (b, q, h) = [numbers(row) for row in data["bracket_s"]]
    (c, y), (d, z) = [numbers(row) for row in data["bracket_L"]]
    need(0 < a < b < Q(1, 3) and 1 < c < left < h < d < Q(7, 5), "root order")
    need(p > 0 > q and y < 0 < z, "bracket signs")
    for i, v, w in ((a, p, left), (b, q, h)):
        need(val(data["P"], i) == v and (1 + 2 * i - i * i) == w * (1 + i * i), "s bracket")
    for i, v in ((c, y), (d, z)):
        need(val(data["F"], i) == v, "L bracket")
    need([256 * x for x in numbers(data["F"])] == numbers(data["resultant"]), "resultant")
    cert = data["mod11"]
    f = cert["monic"]
    need(
        len(f) == 10
        and f[-1] == 1
        and [int(a) % 11 for a in numbers(data["F"])] == times([cert["unit"]], f),
        "mod 11 reduction",
    )
    r = cert["residues"]
    need(len(r) == 10 and r[0] == r[9] == [0, 1], "Frobenius endpoints")
    for a, b in zip(r, r[1:]):
        # In characteristic 11 each coefficient is fixed.
        p = [0] * (11 * (len(a) - 1) + 1)
        p[::11] = a
        while len(p) >= len(f):
            t = p[-1]
            p = plus(p, [0] * (len(p) - len(f)) + [-t * u for u in f])
        need(p == b, "Frobenius residue")
    u, v = cert["bezout"]
    need(plus(times(u, f), times(v, plus(r[3], [0, -1]))) == [1], "Bezout identity")


def read_terms(rows):
    d = {tuple(row[:-1]): Q(row[-1]) for row in rows}
    need(len(d) == len(rows), "duplicate power")
    return d


def local(data):
    terms = data["terms"]

    def cancel(parts):
        out = {}
        for name, scale in parts.items():
            for row in terms[name]:
                for p, c in read_terms(row[-1]).items():
                    key = (*row[:-1], *p)
                    out[key] = out.get(key, 0) + scale * c
        need(not any(out.values()), "local expansion")

    cancel({"energy": -1, "star": 1, "h+": 1, "h-": 1, "g+": 1, "g-": 1, "Q": 1})
    for t in ("g", "h"):
        cancel({t + "_change": 1, t + "_remainder": 1})


def pivots(A):
    # Unit lower factor, in column order.
    size = len(A)
    lower = [[Q(0)] * size for _ in range(size)]
    d = []
    need(A == list(map(list, zip(*A))), "symmetry")
    for j in range(size):
        for i in range(j, size):
            x = A[i][j] - sum(lower[i][k] * d[k] * lower[j][k] for k in range(j))
            if i == j:
                need(x > 0, "nonpositive pivot")
                d.append(x)
            lower[i][j] = x / d[j]
    return d


def blocks(data):
    for key, size in zip("2345", [6, 8, 9, 11]):
        row = data[key]
        for kind, i, j, p, left, h in row["weights"]:
            need(
                len(p) <= 2 and val(p, 1) == Q(left) >= 0 and val(p, Q(7, 5)) == Q(h) >= 0,
                "affine weight",
            )
        A, D, C = mats = [[numbers(r) for r in row["controls"][name]["matrix"]] for name in "ADC"]
        for name, mat in zip("ADC", mats):
            need(
                len(mat) == size and pivots(mat) == numbers(row["controls"][name]["pivots"]),
                "block pivots",
            )
        for i, j in product(range(size), repeat=2):
            p = row["polynomial"][i][j]
            need(
                len(p) <= 3
                and val(p, 1) == A[i][j]
                and val(p, Q(7, 5)) == C[i][j]
                and 4 * val(p, Q(6, 5)) == A[i][j] + 2 * D[i][j] + C[i][j],
                "quadratic interpolation",
            )


def tail(data):
    for edge in ("1", "7/5"):
        row = data[edge]
        mat = row["matrix_in_k"]
        minors = list(map(numbers, row["shifted_minors"]))
        need(
            len(minors) == 5 and all(min(p) >= 0 and p[0] > 0 for p in minors), "tail coefficients"
        )
        need(
            all(len(p) <= 3 for r in mat for p in r)
            and all(len(p) <= 2 * i + 1 for i, p in enumerate(minors, 1)),
            "minor degree",
        )
        # Degree at most ten. Compare at eleven different shifts.
        for t in range(11):
            ds = pivots([[val(p, t + 5) for p in r] for r in mat])
            det = Q(1)
            for i, d in enumerate(ds):
                det *= d
                need(det == val(minors[i], t), "tail determinant")


def base(data):
    half = Q(1, 2)
    domains = [
        [(0, 1), None],
        [(0, half), (0, half)],
        [(0, half), (half, None)],
        [(half, 1), (0, None)],
    ]
    for name in ("n2/S", "det/S^2"):
        entry = data[name]
        for boxid, (box, bounds) in enumerate(zip(entry["boxes"], domains, strict=True)):
            # First substitute S=L or S=2L+u with the binomial theorem.
            out = {}
            for (i, j, k), v in read_terms(entry["polynomial"]).items():
                for t in range(j + 1 if boxid else 1):
                    power = i + j - t, t, k
                    coeff = comb(j, t) * 2 ** (j - t) if boxid else 1
                    out[power] = out.get(power, 0) + v * coeff
            out = {p: v for p, v in out.items() if v}
            deg = [max(axis) for axis in zip(*out)]
            need(deg == box["degrees"], "base degrees")
            faces = [(0, 0, 0)]
            for axis, interval in enumerate(bounds):
                if interval is None:
                    continue
                a, b = interval
                if b is not None:
                    faces += [p[:axis] + (deg[axis],) + p[axis + 1 :] for p in faces]
                table = [
                    transformed(i, deg[axis], Q(a), None if b is None else Q(b))
                    for i in range(deg[axis] + 1)
                ]
                nxt = {}
                for p, c in out.items():
                    for i, t in enumerate(table[p[axis]]):
                        power = p[:axis] + (i,) + p[axis + 1 :]
                        nxt[power] = nxt.get(power, 0) + c * t
                out = {p: v for p, v in nxt.items() if v}
            need(out == read_terms(box["terms"]) and min(out.values()) > 0, "base transform")
            required = {p: out.get(p, 0) for p in faces}
            need(required == read_terms(box["faces"]) and min(required.values()) > 0, "base faces")


def check(data):
    signs(data)
    root(data["root"])
    local(data["local"])
    blocks(data["blocks"])
    tail(data["tail"])
    base(data["base"])
