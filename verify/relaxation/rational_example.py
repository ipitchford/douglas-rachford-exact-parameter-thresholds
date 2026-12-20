#!/usr/bin/env python3
"""Stand-alone replay of a counterexample just above the exact endpoint."""

from fractions import Fraction as Q


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def mul(r, a):
    return tuple(r * x for x in a)


def sub(a, b):
    return add(a, mul(-1, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def step(w, slope, slopes):
    x = (w[0] / 2, w[1], w[2])
    reflected = sub(mul(2, x), w)
    y = sub(reflected, slope)
    active = dot(slope, y)
    if active < 0 or any(dot(m, y) != active for m in slopes):
        raise ValueError("support planes must tie at a nonnegative value")
    return sub(x, y), active


def main():
    lam = Q("1.396642")
    b, d, t, height = Q("-0.8813"), Q("1.3913"), Q("3.772"), Q(400)
    U = ((b - d) ** 2 - (lam - 1) * t * t) / lam
    W = (b - d) * d
    u = (Q(0), U / t, height)
    v = (Q(0), t, Q(0))
    Z = (Q(0), W / t, (d * d - U * W / (t * t)) / height)
    m1 = add((b, 0, 0), add(u, v))
    m2 = add((d, 0, 0), u)
    w = add(add((2, 0, 0), Z), add(mul(1 + lam, u), mul(lam, v)))
    r, g1 = step(w, m1, [m1, m2])
    r2, g2 = step(sub(w, mul(lam, r)), m2, [m1, m2])
    gap = (1 + lam) ** 2 * dot(r2, r2) - dot(w, w)
    relative = gap / dot(w, w)
    if not (g1 > 0 and g2 == 0 and gap > Q(8, 10**6) and Q(9, 10**12) < relative < Q(10, 10**12)):
        raise ValueError("rational witness failed")
    print("PASS  rational example lambda =", lam)
    print("gap =", gap)
    print("gap / ||w1||^2 =", relative)


if __name__ == "__main__":
    main()
