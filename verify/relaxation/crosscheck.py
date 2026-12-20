"""Secondary calculation using remainder changes instead of raw slacks.

The three evaluation points in each parameter suffice for matrix entries
of degree at most two. This module does not import the derivation code.
"""

from fractions import Fraction as Q
from itertools import product
import sympy as sp


def need(ok, label):
    if not ok:
        raise ValueError(label)


def ev(row, x):
    return sum(Q(v) * x**i for i, v in enumerate(row))


def matcheck(matrix, fun):
    """Recover M_ij by [Q(e_i+e_j)-Q(e_i-e_j)]/4."""
    n = len(matrix)
    for i, j in product(range(n), repeat=2):
        u, v = ([Q(p == q) for p in range(n)] for q in (i, j))
        got = (fun([a + b for a, b in zip(u, v)]) - fun([a - b for a, b in zip(u, v)])) / 4
        need(got == Q(matrix[i][j]), (i, j, got, matrix[i][j]))


def check(data, paper):
    def local(k, a, b, v):
        S = k * L
        return (
            2 * L * a * a
            + 2 * S * a * (b - v)
            + 2 * k * (S - 1) * b * b
            + k * (S * (2 - L) + 2 * (1 - L)) * v * v
        )

    def block(vec):
        a = vec[0]
        b, v = vec[1 : m + 1], vec[m + 1 : 1 + 2 * m]
        e = vec[-1] if m < 4 else Q(0)
        ans = 0
        for j in range(m):
            w = 1 + (m - j) * L
            ej = e + sum((1 + (m - i - 1) * L) * v[i] for i in range(j, m))
            ans += local(j + 1, a, b[j], v[j])
            ans += H[j] * b[j] * (2 * L * a + 2 * w * b[j] - L * ej)
            ans += G[j] * (v[j] - b[j]) * (L * a + (w - 1) * (b[j] + v[j]) - L * ej)
            if j + 1 < m:
                Dh = L * v[j] + 2 * (b[j + 1] - b[j])
                Dg = L * v[j] + v[j + 1] - v[j] + b[j + 1] - b[j]
                ans += (
                    y[j] * (v[j] - b[j]) * Dg
                    - X[j] * b[j + 1] * Dh
                    - Y[j] * (v[j + 1] - b[j + 1]) * Dg
                )
            a += b[j]
        return ans + ((e**2 + 2 * a * a) if m < 4 else 0)

    for line in (
        paper.split("% BEGIN BLOCK INPUT")[1].split("% END BLOCK INPUT")[0].splitlines()[2:]
    ):
        index, *cols = line.split(chr(92) * 2)[0].replace("$", "").split("&")
        m = int(index)
        H, G, y, X, Y = [
            [Q(0)] * m if col.strip() == "---" else [Q(x) for x in col.strip().split(",")]
            for col in cols
        ]
        for L in (Q(1), Q(6, 5), Q(7, 5)):
            matcheck(
                [[ev(c, L) for c in row] for row in data["blocks"][str(m)]["polynomial"]], block
            )
    print("PASS  cross-check", "12 block matrices by polarization from changes of remainder")

    def tail(vec):
        a, b, v, t, u = vec
        return (
            local(k, a, b, v)
            + local(k + 1, a + b, t, u)
            + k * k * (v - b) * (L * v + u - v + t - b)
        )

    for edge, obj in data["tail"].items():
        L = Q(edge)
        for k in (5, 6, 7):
            matcheck([[ev(c, k) for c in row] for row in obj["matrix_in_k"]], tail)
    print("PASS  cross-check", "6 tail matrices by polarization")
    s, t = sp.symbols("s t")
    a = 1 + s * s
    b = 1 + 2 * s - s * s
    c = 1 - 2 * s - s * s
    q = 4 * (1 - s) / a
    ell = b / a
    D = (1 - s) * a * b
    for name, weights in [
        (
            "J",
            [
                4 * (1 + s) ** 2 * (3 * s * s - 2 * s + 1) / D,
                4 * (1 - s) * (3 * s * s + 2 * s + 1) / (a * b),
                4 * s * c / ((1 - s) * a),
                4 * (1 - s) / a,
                4 * s * a / ((1 - s) * b),
                4 * (1 + s) ** 2 * c / D,
            ],
        ),
        ("K", [q, 2 * (1 + ell), 8 * s / a, q, 0, 2 * (1 + ell)]),
    ]:
        for key, val in zip(["-12", "-21", "row1", "row2", "col1", "col2"], weights):
            record = data["two"][name]["weights"][key]
            need(
                sp.cancel(val * ev(record["denominator"], s) - ev(record["numerator"], s)) == 0, key
            )
    print("PASS  cross-check", "12 multiplier signs")
    m = (2 * s * s + s + 1) * (3 * s * s - 2 * s + 1) / (2 * (1 - s) * (1 - s * s - 2 * s**3))
    p = sp.factor(2 * (1 - m) / ell)
    z = 4 * s / a
    B = p - 1
    E = sp.factor((2 + 2 * s / (1 - s) - z * p) / (1 + ell - z) - m)
    V = sp.factor((B - E) * E / (z - ell))
    W = (B - E) * E
    lam = ell + t
    g = (
        (1 + lam) ** 2 * (1 - lam * p / 2 + E) ** 2
        - 4
        - 2 * (1 + lam) * ((B - E) ** 2 - (lam - 1) * V + E**2)
        - lam * lam * V
        - 2 * lam * W
        - W**2 / V
    )
    for i, (num, den) in enumerate(data["witness"]["coefficients"]):
        c = sp.diff(g, t, i).subs(t, 0) / sp.factorial(i)
        need(sp.cancel(sp.together(c * ev(den, s) - ev(num, s))) == 0, i)
    print("PASS  cross-check", "5 shifted coefficients")
