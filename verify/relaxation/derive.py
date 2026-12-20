"""Exact construction from the identities in the paper. All indices exported from one."""

from math import comb
import sympy as s

R = s.Rational
x, L, k = s.symbols("x L k")
HI = R(7, 5)
P = 4 * x**9 - 14 * x**8 - 6 * x**7 - 29 * x**6 + 16 * x**5 - 7 * x**4 - 6 * x**3 - 7 * x**2 + 1
F = (
    5 * L**9
    + 5 * L**8
    - 38 * L**7
    + 10 * L**6
    + 49 * L**5
    - 103 * L**4
    + 336 * L**3
    - 232 * L**2
    - 144 * L
    + 16
)
lo, hi = R("0.32451888812546100"), R("0.32451888812546101")
ll, lh = R("1.3966414523312319"), R("1.3966414523312320")


class Failure(Exception):
    pass


def require(test, label):
    if not test:
        raise Failure(label)


def same(u, v, label):
    require(s.cancel(s.together(u - v)) == 0, label)


def qmatrix(expr, variables):
    q = s.hessian(expr, variables) / 2
    vec = s.Matrix(variables)
    same(expr, vec.dot(q * vec), "quadratic reconstruction")
    return q


def dense(expr, var=x):
    return list(reversed(s.Poly(expr, var, domain=s.QQ).all_coeffs()))


def sparse(expr, args):
    poly = expr if isinstance(expr, s.Poly) else s.Poly(expr, *args, domain=s.QQ)
    return [[*power, coeff] for power, coeff in poly.terms() if coeff]


def frac(expr, var=x, a=0):
    n, d = s.fraction(s.cancel(s.together(expr)))
    if d.subs(var, a) < 0:
        n, d = -n, -d
    return n, d


def rat(expr):
    n, d = frac(expr)
    return [dense(n), dense(d)]


def sign(expr, a=lo, b=hi, strict=True, var=x):
    n, d = frac(expr, var, a)

    def test(p, strong):
        p = s.Poly(p, var, domain=s.QQ)
        if p.is_zero:
            require(not strong, "zero in strict sign test")
            return [0]
        coeff = cover(p, 0, a, b).all_coeffs()[::-1]
        # Weak inequalities can vanish on the right.
        coeff += [0] * (p.degree() + 1 - len(coeff))
        require(min(coeff) >= 0 and (not strong or min(coeff[0], coeff[-1]) > 0), "interval sign")
        return coeff

    return dict(
        interval=[a, b],
        strict=strict,
        numerator=dense(n, var),
        denominator=dense(d, var),
        factors=[str(s.factor(n)), str(s.factor(d))],
        transformed_n=test(n, strict),
        transformed_d=test(d, True),
    )


def root_checks(bad):
    t = (1 + 2 * x - x * x) / (1 + x * x)
    require(P.subs(x, lo) > 0 > P.subs(x, hi), "root bracket")
    require(1 < ll < t.subs(x, lo) < t.subs(x, hi) < lh < HI, "mapped interval")
    f = F + int(bad == "polynomial")
    g = (1 + x * x) * L - (1 + 2 * x - x * x)
    rows = []
    for poly, count in [(P, 2), (g, 9)]:
        row = s.Poly(poly, x).all_coeffs()
        rows.extend([[0] * i + row + [0] * (count - 1 - i) for i in range(count)])
    det = s.Matrix(rows).det(method="domain-ge")
    same(det, 256 * f, "elimination")
    require(f.subs(L, ll) < 0 < f.subs(L, lh), "F bracket")
    same(s.resultant(P, g, x), det, "Sylvester")
    require(s.Poly(f, L).content() == 1, "primitive")
    mod = s.Poly(f, L, modulus=11).monic()
    X = s.Poly(L, L, modulus=11)
    residues = [X]
    for _ in range(9):
        residues.append((residues[-1] ** 11).rem(mod))
    U, V, gcd = mod.gcdex(residues[3] - X)
    require(
        mod.degree() == 9
        and residues[9] == X
        and gcd.is_one
        and U * mod + V * (residues[3] - X) == gcd,
        "irreducible mod 11",
    )

    def fp(poly):
        return [int(v) % 11 for v in reversed(poly.all_coeffs())]

    return t, dict(
        P=dense(P),
        F=dense(f, L),
        ell=rat(t),
        bracket_s=[[a, P.subs(x, a), t.subs(x, a)] for a in (lo, hi)],
        bracket_L=[[a, f.subs(L, a)] for a in (ll, lh)],
        signs={
            "-P'/x": sign(-s.diff(P, x) / x, 0, R(1, 3)),
            "ell'": sign(s.diff(t, x), 0, R(1, 3)),
            "F'": sign(s.diff(f, L), ll, lh, var=L),
        },
        sylvester=[[dense(v, L) for v in row] for row in rows],
        resultant=dense(det, L),
        mod11=dict(
            unit=5, monic=fp(mod), residues=[fp(r) for r in residues], bezout=[fp(U), fp(V)]
        ),
    )


def flow(M):
    # Coefficients of I_{ji}, I_{*i} and I_{i*}, in that order.
    rows, cols = M * s.ones(2, 1), M.T * s.ones(2, 1)
    data = {
        "-12": -M[0, 1],
        "-21": -M[1, 0],
        "row1": rows[0],
        "row2": rows[1],
        "col1": cols[0],
        "col2": cols[1],
    }
    for i in range(2):
        same(M[i, 1 - i] - M[1 - i, i] - rows[i] + cols[i], 0, "value cancellation")
    return dict(
        entries=[
            [sign(M[i, j] if i == j else -M[i, j], 0, R(1, 3), False) for j in range(2)]
            for i in range(2)
        ],
        signed_matrix=[[rat(v) for v in row] for row in M.tolist()],
        weights={key: sign(v, 0, R(1, 3), False) for key, v in data.items()},
    )


def two(t, bad):
    c = 1 + t
    q = 4 * (1 - x) / (1 + x * x)
    r = 4 * c * (2 + t - t * t) / (t * q)
    j = (2 * t * t + q - 2) / t
    J = s.Matrix([[2 * t + r / c, -r], [-j, 2 * c * (1 - t) + c * j]])
    K = s.Matrix([[2 * c, -q], [-2 * c, 2 * c + q]])
    if bad == "multiplier":
        K[0, 1] += 1
    # Full coordinates (e, v, A, B, d2). Check the constant trajectory
    # direction too, without eliminating it in advance.
    e, v, A, B, u = s.eye(5).tolist()
    e, v, A, B, u = [s.Matrix([row]) for row in [e, v, A, B, u]]
    w = c * u + e
    D = (u + v).col_join(u)
    a = A.col_join(B)
    Z = w.col_join(w - t * (u + v)) - 2 * a
    Y = Z + a - D
    Q = w.T * w - c * c * u.T * u - a.T * J * Z - (D - a).T * K * Y
    Q = ((Q + Q.T) / 2).applyfunc(s.cancel)
    h, z = 2 * x / (1 - x), 4 * x / (1 + x * x)
    g = e - z * v + h * A
    M = (Q - g.T * g).applyfunc(s.cancel)
    for i in range(5):
        for j0 in range(5):
            if i not in (2, 3) or j0 not in (2, 3):
                same(M[i, j0], 0, "two-step square")
    m = M[2:4, 2:4]
    den = (1 - x) * (1 + x * x) * (1 + 2 * x - x * x)
    same(m.det(), 16 * P / den**2, "two-step determinant")
    same(m[1, 1], 8 * (1 - x * x - 2 * x**3) / ((1 + x * x) * (1 + 2 * x - x * x)), "last pivot")
    ratio = (2 * x * x + x + 1) * (3 * x * x - 2 * x + 1) / (2 * (1 - x) * (1 - x * x - 2 * x**3))
    same(m[0, 1] + ratio * m[1, 1], 0, "kernel slope")
    T = m[1, 1]
    H = g.col_join(B - ratio * A).col_join(A)
    piv = s.diag(1, T, 16 * P / (den**2 * T))
    for val in Q - H.T * piv * H:
        same(val, 0, "two-step Gram factorization")

    def matrix(mat):
        return [[rat(v) for v in row] for row in mat.tolist()]

    return (ratio, h, z), dict(
        J=flow(J),
        K=flow(K),
        coordinates=["e", "v", "A", "B", "d2"],
        gram=matrix(Q),
        factor_rows=matrix(H),
        diagonal=[rat(v) for v in piv.diagonal()],
        AB=matrix(m),
        determinant=rat(m.det()),
        signs={
            key: sign(val, 0, R(1, 3))
            for key, val in {
                "T": T,
                "Delta": den,
                "1-x": 1 - x,
                "1-x^2-2x^3": 1 - x * x - 2 * x**3,
                "ell": t,
                "q": q,
                "1+ell": c,
            }.items()
        },
    )


def witness(t, ratio, h, z, bad):
    # Parameters evaluated at the root. All denominators are nonzero
    # throughout the enclosing rational interval.
    p = s.factor(2 * (1 - ratio) / t)
    B = p - 1
    D = s.factor((2 + h - z * p) / (1 + t - z) - ratio)
    V = s.factor((B - D) * D / (z - t))
    # Generic feasibility and gap in the basis e1, u, v, Z. The fourth
    # vector is dependent. Realisability is checked separately below.
    b, d, v, M = s.symbols("b d V M")
    U = ((b - d) ** 2 - (L - 1) * v) / L
    W = (b - d) * d
    C = d * d - U * W / v
    gram = s.Matrix(
        [
            [1, 0, 0, 0],
            [0, M + U * U / v, U, d * d],
            [0, U, v, W],
            [0, d * d, W, W * W / v + C * C / M],
        ]
    )
    realization = s.Matrix([[1, 0, 0, 0], [0, U, v, W], [0, M, 0, C]])
    for val in gram - realization.T * s.diag(1, 1 / v, 1 / M) * realization:
        same(val, 0, "Gram realization")
    E, u, a, Z = s.eye(4).columnspace()

    def dot(A, B):
        return A.dot(gram * B)

    def step(w, slope):
        x0 = w - w[0] * E / 2
        y0 = 2 * x0 - w - slope
        return y0, x0 - y0

    w1 = 2 * E + (1 + L) * u + L * a + Z
    m1 = b * E + u + a
    m2 = d * E + u
    y1, d1 = step(w1, m1)
    y2, d2 = step(w1 - L * d1, m2)
    same(dot(m1 - m2, y1), 0, "first tie")
    same(dot(m1, y2), 0, "second tie 1")
    same(dot(m2, y2), 0, "second tie 2")
    C1 = -b * b + L * (U**2 / v + U) + (L - 1) * (U + v) + b * d
    same(dot(m1, y1), L * M + C1, "first activity")
    gap = (
        (1 + L) ** 2 * (1 - L * (1 + b) / 2 + d) ** 2
        - 4
        - 2 * (1 + L) * ((b - d) ** 2 - (L - 1) * v + d * d)
        - L**2 * v
        - 2 * L * W
        - W**2 / v
    )
    same((1 + L) ** 2 * dot(d2, d2) - dot(w1, w1), gap - C**2 / M, "gap expansion")
    gamma = gap.subs({b: B, d: D, v: V})
    if bad == "witness":
        gamma -= R(1, 10**20)
    same(
        gamma.subs(L, t),
        -2 * P / ((1 - x) ** 2 * (1 + x * x) * (1 + 2 * x - x * x) * (1 - x * x - 2 * x**3)),
        "witness equality at endpoint",
    )
    # Coefficients in L-t by differentiation of a polynomial of degree 4.
    require(s.Poly(gap, L).degree() == 4, "gap degree")
    g = [
        s.cancel(s.together(s.diff(gap, L, i).subs({b: B, d: D, v: V, L: t}) / s.factorial(i)))
        for i in range(1, 5)
    ]
    g0 = s.cancel(s.together(gamma.subs(L, t)))
    return dict(
        parameters={
            name: sign(val)
            for name, val in {
                "ell": t,
                "1+ell-z": 1 + t - z,
                "ell-z": t - z,
                "E": D,
                "-B": -B,
                "V": V,
            }.items()
        },
        p=rat(p),
        Gamma_at_ell=rat(g0),
        Gamma_at_ell_factors=list(map(str, map(s.factor, frac(g0)))),
        coefficients=[rat(val) for val in [g0, *g]],
        signs={
            key: sign(val)
            for key, val in {"g1": g[0], "g2": g[1], "g2+g3": g[1] + g[2], "g4": g[3]}.items()
        },
    )


def base(k0, a, b, r):
    S = k0 * L
    return (
        2 * L * a * a
        + 2 * S * a * (b - r)
        + 2 * k0 * (S - 1) * b * b
        + k0 * (S * (2 - L) + 2 * (1 - L)) * r * r
    )


def local():
    # b and r here are increments of the smooth slope and of the residual.
    d, a, b, r, e, w = s.symbols("d a b r e omega")
    h, g, hp, gp = s.symbols("h g hp gp")
    state = e + w * d
    nxt = state - L * d
    z, zp = state - 2 * a, nxt - 2 * (a + b)
    y, yp = z + a - d, zp + a + b - d - r
    T, S = (k - 1) * L, k * L
    H, G = a * z - h, (d - a) * y - g
    H1, G1 = (a + b) * zp - hp, (d + r - a - b) * yp - gp

    def potential(W, t, u, v):
        return W**2 + 2 * t * u + (t * t + 2 * t) * v * v

    E = potential(state, T, h + g, d)
    Ep = potential(nxt, S, hp + gp, d + r)
    same(nxt - (w - L) * (d + r), e - (w - L) * r, "state recursion")
    same(d * state, H + G + h + g + a * a + d * d, "pairing")
    same(
        E.subs(w, 1) - (T + 1) ** 2 * d * d,
        (e * e + 2 * a * a + 2 * (H + G) + 2 * (T + 1) * (h + g)).subs(w, 1),
        "terminal",
    )
    p, q = 2 * k * (S - L), 2 * k * (S + 1 - L)
    A = hp - h - a * (zp - z)
    B = h - hp + (a + b) * (zp - z)
    C = gp - g - (d - a) * (yp - y)
    D = g - gp + (d + r - a - b) * (yp - y)
    same(
        E - Ep,
        2 * L * (H + G) + p * A + (p + 2 * S) * B + q * C + (q + 2 * S) * D + base(k, a, b, r),
        "one-step identity",
    )
    same(H - H1 - w / L * A - (w - L) / L * B, b * (2 * a + 2 * w / L * b - e), "h transfer")
    same(
        G - G1 - (w - 1) / L * C - (w - L - 1) / L * D,
        (r - b) * (a + (w - 1) / L * (b + r) - e),
        "g transfer",
    )
    # Verify both second-difference substitutions on arbitrary data.
    v, f, u = [s.symbols(name + "0:3") for name in ("v", "f", "u")]

    def slack(i, j):
        return f[i] - f[j] - u[j] * (v[i] - v[j])

    for i, j in [(0, 2), (2, 0)]:
        same(
            slack(j, i) - 2 * slack(1, i) - slack(i, 1) - slack(j, 1),
            (u[1] - u[i]) * (v[0] - 2 * v[1] + v[2]),
            "triple",
        )
    args = (e, d, a, b, r, h, g, hp, gp)

    def expand(expr):
        return [
            [*exp, sparse(coeff, (k, L, w))] for exp, coeff in s.Poly(expr, *args).terms() if coeff
        ]

    pieces = {
        "energy": E - Ep,
        "star": 2 * L * (H + G),
        "h+": p * A,
        "h-": (p + 2 * S) * B,
        "g+": q * C,
        "g-": (q + 2 * S) * D,
        "Q": base(k, a, b, r),
        "h_change": L * (H1 - H) + w * A + (w - L) * B,
        "g_change": L * (G1 - G) + (w - 1) * C + (w - L - 1) * D,
        "h_remainder": b * (2 * L * a + 2 * w * b - L * e),
        "g_remainder": (r - b) * (L * a + (w - 1) * (b + r) - L * e),
    }
    return dict(
        variables=list(map(str, args)),
        parameters=[str(k), str(L), str(w)],
        terms={key: expand(val) for key, val in pieces.items()},
    )


def pd(q, label):
    require(q == q.T, label + " symmetry")
    pivots = []
    for i in range(q.rows):
        a = q[0, 0]
        require(a.is_Rational and a > 0, f"{label} pivot {i + 1}")
        pivots.append(a)
        q = q[1:, 1:] - q[1:, :1] * q[:1, 1:] / a
    return pivots


# H, G (actual transfer coefficients), y (forward g), X (backward h),
# Y (backward g). Missing weights are zero. m counts updates.
TABLE = {
    2: (["1/5", "11/5"], [0, 1], [1], [1], [0]),
    3: (["1/8", 0, "3/2"], ["-1/4", "1/4", "7/4"], ["3/8", "7/2"], ["3/2", 0], ["5/8", 0]),
    4: ([0] * 4, [0] * 4, [1, 2, 8], ["3/2", "3/2", 4], ["3/4", 0, 0]),
    5: ([0] * 5, [0] * 5, [1, 2, 8, 12], ["3/2", "3/2", 4, 0], ["3/4", 0, 0, 0]),
}


def short(m, bad):
    """Rebuild from raw oriented inequalities and the actual state recursion."""
    H, G, y, X, Y = [[R(v) for v in row] for row in TABLE[m]]
    if bad == "weight" and m == 4:
        y[0] += R(1, 100)
    if bad == "prefix" and m == 5:
        Y[0] = 0
    n = m + 1
    d0, e = s.symbols("d0 e")
    a0 = s.Symbol("a0")
    b = s.symbols("b0:" + str(m))
    r = s.symbols("r0:" + str(m))
    a, d = [a0], [d0]
    for i in range(m):
        a.append(a[-1] + b[i])
        d.append(d[-1] + r[i])
    if m <= 3:
        w1 = e + d[-1] + L * sum(d[:-1])
        variables = (a0, *b, *r, e)
    else:
        w1 = e
        variables = (a0, *b, *r)
    state = [w1 - L * sum(d[:i]) for i in range(n)]
    z = [state[i] - 2 * a[i] for i in range(n)]
    points = [z, [z[i] + a[i] - d[i] for i in range(n)]]
    slopes = [a, [d[i] - a[i] for i in range(n)]]
    vals = [s.symbols(t + "0:" + str(n)) for t in ("h", "g")]
    T = m * L
    if m <= 3:
        goal = w1**2 - (1 + T) ** 2 * d[-1] ** 2
    else:
        goal = (
            w1**2
            - state[-1] ** 2
            - 2 * T * (vals[0][-1] + vals[1][-1])
            - (T * T + 2 * T) * d[-1] ** 2
        )
    combined = []
    rem = goal
    for kind, (v, u, f, A, forward, back) in enumerate(
        zip(points, slopes, vals, [H, G], [[0] * (m - 1), y], [X, Y])
    ):
        weights = {}

        def add(i, j, wt):
            weights[i, j] = weights.get((i, j), 0) + wt

        for i in range(m):
            idx = i + 1
            omega = 1 + (m - i) * L
            add(-1, i, 2 * L)
            add(-1, i, -L * A[i])
            add(-1, i + 1, L * A[i])
            p = 2 * idx * ((idx - 1) * L + kind)
            add(i + 1, i, p + A[i] * (omega - kind))
            add(i, i + 1, p + 2 * idx * L + A[i] * (omega - kind - L))
        if m <= 3:
            add(-1, m, 2)
            add(m, -1, 2 * (1 + T))
        for i in range(m - 1):
            for j, h, val in [(i, i + 2, forward[i]), (i + 2, i, back[i])]:
                add(h, j, val)
                add(i + 1, j, -2 * val)
                add(j, i + 1, -val)
                add(h, i + 1, -val)
        V, U, D = [list(row) + [s.S.Zero] for row in (v, u, f)]
        for (i, j), wt in weights.items():
            coeff = dense(wt, L)
            vals2 = [s.sympify(wt).subs(L, point) for point in (1, HI)]
            require(len(coeff) <= 2 and min(vals2) >= 0, f"weight m={m}, kind={kind}, {i},{j}")

            def index(i0):
                return "*" if i0 == -1 else i0 + 1

            combined.append(["hg"[kind], index(i), index(j), coeff, *vals2])
            rem -= wt * (D[i] - D[j] - U[j] * (V[i] - V[j]))
    rem = s.expand(rem)
    require(rem.free_symbols <= set(variables) | {L}, "short block cancellation")
    Q = qmatrix(rem, variables)
    require(all(s.degree(val, L) <= 2 for val in Q), "short block degree")
    A, B, C = [Q.subs(L, point) for point in (1, R(6, 5), HI)]
    controls = {}
    for name, mat in [("A", A), ("D", 2 * B - (A + C) / 2), ("C", C)]:
        controls[name] = dict(matrix=mat.tolist(), pivots=pd(mat, f"block m={m} matrix {name}"))
    return dict(
        weights=combined,
        coordinates=["a1"]
        + ["b" + str(i + 1) for i in range(m)]
        + ["v" + str(i + 1) for i in range(m)]
        + (["eN"] if m <= 3 else []),
        polynomial=[[dense(v, L) for v in row] for row in Q.tolist()],
        controls=controls,
    )


def tail(bad):
    a, b, r, t, u = s.symbols("a b r t u")
    multiplier = k * k if bad != "tail" else 0
    # After the forward triple is inserted, the modified g weights.
    for i, loss, rev in [(k, 2, 0), (k, 1, 1), (k + 1, 1, 0)]:
        weight = 2 * i * ((i - 1 + rev) * L + 1) - loss * multiplier
        for ell in (1, HI):
            coeff = s.Poly(weight.subs(L, ell), k).shift(5).all_coeffs()
            require(min(coeff) >= 0, "tail weight")
    expr = (
        base(k, a, b, r) + base(k + 1, a + b, t, u) + multiplier * (r - b) * (L * r + u - r + t - b)
    )
    same(s.diff(expr, L, 2), -2 * k * k * r * r - 2 * (k + 1) ** 2 * u * u, "tail concavity")
    Q = qmatrix(expr, (a, b, r, t, u))
    outputs = {}
    for ell in (1, HI):
        A = Q.subs(L, ell)
        minors = []
        for i in range(1, 6):
            p = s.Poly(A[:i, :i].det(method="domain-ge"), k).shift(5)
            require(min(p.all_coeffs()) >= 0 and p.TC() > 0, f"tail minor {i}, lambda={ell}")
            minors.append(p.all_coeffs()[::-1])
        outputs[str(ell)] = dict(
            shifted_minors=minors, matrix_in_k=[[dense(c, k) for c in row] for row in A.tolist()]
        )
    return outputs


def cover(p, axis, a, b=None):
    """On [a,b] substitute (a+b*t)/(1+t), or use a+t on [a,infinity)."""
    d = p.degree(axis)
    data = {}
    for exps, c in p.terms():
        i = exps[axis]
        for j in range(i + 1):
            v = c * comb(i, j) * a ** (i - j) * (b**j if b is not None else 1)
            if not v:
                continue
            for h in range(d - i + 1 if b is not None else 1):
                e = list(exps)
                e[axis] = j + h
                key = tuple(e)
                data[key] = data.get(key, 0) + v * comb(d - i, h)
    out = s.Poly.from_dict(data, *p.gens, domain=s.QQ)
    return out


def small(bad):
    S, v = s.symbols("S v")
    c, wp = S + v + 1, v + 1
    w = wp + L
    # Check the square completion independently of the parameter choice.
    K, E, B = s.symbols("K eta B")
    q = 2 - E
    sig = 2 * S / (B * c)
    rho = S * (1 - E) + sig
    R0 = (1 - E) * B * c + 2
    a, e, b, r = s.symbols("a e b r")
    eps0, eps1 = K * (1 / w - 1 / c), K * (1 / wp - 1 / c)
    ke = K * L / (w * wp)
    pp = (
        base(k, a, b, r).subs(k, S / L)
        + sig * b * (2 * a + 2 * w / L * b - e)
        + E * ((S - L) * a * a - S * (a + b) ** 2)
        + eps1 * (e - wp * r) ** 2
        - eps0 * e**2
    )
    n1 = (
        K * q * B**2 * c**2 * (2 * S * (S - 1) - L * E * S)
        + 4 * K * q * S * w * B * c
        - q * S**2 * w * wp
        - K * S**2 * R0**2
    )
    n2 = (
        q * c**2 * (S**2 * (2 - L) + 2 * S * (1 - L))
        + K * q * L * S * wp * c
        - K * q * S**2 * w * wp
        - S**2 * c**2
    )
    n12 = S**2 * (R0 * c - q * w * wp)
    expected = (
        ke * (e - (sig * b / 2 + K * S * r / c) / ke) ** 2
        + q * L * (a - (S * r - rho * b) / (q * L)) ** 2
        + (
            n1 * b * b / (K * q * B**2 * c**2)
            + 2 * n12 * b * r / (q * B * c**2)
            + n2 * r * r / (q * c**2)
        )
        / L
    )
    same(pp, expected, "base Schur identity")
    params = {K: 1 - 7 * L / 10, E: R(7, 10) - 13 * L / 20, B: S + 1 - 7 * L / 20}
    if bad == "base":
        params[K] = 3

    def specialize(val):
        return s.Poly(val.subs(params), L, S, v, domain=s.QQ)

    p1, p2, p12, kap = map(specialize, [n1, n2, n12, K])
    s0 = s.Poly(S, L, S, v, domain=s.QQ)
    tests = [p2.exquo(s0), (p1 * p2 - kap * p12**2).exquo(s0 * s0)]
    outputs = {}
    for name, p in zip(("n2/S", "det/S^2"), tests):
        first = s.Poly(p.as_expr().subs(S, L), L, S, v, domain=s.QQ)
        later = s.Poly(p.as_expr().subs(S, 2 * L + S), L, S, v, domain=s.QQ)
        half = R(1, 2)
        boxes = []
        for poly, bounds in [
            (first, [(0, 1), None]),
            (later, [(0, half), (0, half)]),
            (later, [(0, half), (half, None)]),
            (later, [(half, 1), (0, None)]),
        ]:
            deg = poly.degree_list()
            finite = []
            for i, pair in enumerate(bounds):
                if pair:
                    if pair[1] is not None:
                        finite.append(i)
                    poly = cover(poly, i, *pair)
            require(poly.degree_list() == deg, "base degree preservation")
            require(min(poly.coeffs()) >= 0 and poly.TC() > 0, "base coefficient cover")
            faces = []
            for mask in range(2 ** len(finite)):
                power = [0, 0, 0]
                for i, axis in enumerate(finite):
                    if mask & (1 << i):
                        power[axis] = deg[axis]
                value = poly.coeff_monomial(tuple(power))
                require(value > 0, "base closed face")
                faces.append([*power, value])
            boxes.append(dict(bounds=bounds, degrees=deg, terms=sparse(poly, None), faces=faces))
        outputs[name] = dict(polynomial=sparse(p, None), boxes=boxes)
    return outputs


NAMES = ("root", "two", "witness", "local", "blocks", "tail", "base")


def derive(bad=None):
    data = {}
    if bad in (None, "polynomial", "multiplier", "witness"):
        t, data["root"] = root_checks(bad)
        pars, data["two"] = two(t, bad)
        data["witness"] = witness(t, *pars, bad)
    if bad is None:
        data["local"] = local()
    if bad in (None, "weight", "prefix"):
        data["blocks"] = {str(m): short(m, bad) for m in TABLE}
    if bad in (None, "tail"):
        data["tail"] = tail(bad)
    if bad in (None, "base"):
        data["base"] = small(bad)
    return data
