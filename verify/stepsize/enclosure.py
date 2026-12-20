"""Centered sparse integer polynomials for the complete six-step box.

A key is a sorted tuple of variable indices, with multiplicity.  Scalars
represent actual values times a known denominator.  h is *unscaled*,
so variable i is encoded by point[i] + K h_i with denominator K.
"""
from fractions import Fraction as Q
from forms import pack, unpack, require


class Poly(dict):
    def __add__(self, other):
        result = Poly(self)
        for key, value in other.items():
            result[key] = result.get(key, 0) + value
        return result

    def __mul__(self, other):
        if isinstance(other, int):
            return Poly({k: other*v for k, v in self.items()}) if other else Poly()
        result = Poly()
        for i, a in self.items():
            for j, b in other.items():
                key = tuple(sorted(i+j))
                result[key] = result.get(key, 0) + a*b
        return result

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + (-1)*other

    def center(self):
        return self.get((), 0)

    def norms(self, scale):
        sums = [0]*4
        for monomial, a in self.items():
            require(len(monomial) <= 3, 'degree above three')
            sums[len(monomial)] += abs(a)
        return tuple(Q(v, scale) for v in sums[1:])


def combine(coeffs, variables):
    return sum((a*z for a, z in zip(coeffs, variables, strict=True) if a), Poly())


def expand(point, K, rows, active):
    """Return numerators for Phi, G, S, slacks, weights over K^3,K,K^2,K^2,K."""
    require(len(rows) == 79 and len(set(active)) == len(active) == 49
            and all(0 <= i < 79 for i in active), 'row inventory')
    Z = [Poly({(): z, (i,): K}) for i, z in enumerate(point)]
    x, q, y, s = Z[:78], Z[78:102], Z[102:151], Z[151]
    one = Poly({(): K})
    G = unpack(x, 12)
    slacks = [K*(combine(a, x)+combine(b, q)) + s*combine(r, x)
              for a, r, b in rows]
    dual = [K*one] + [Poly() for _ in range(77)]
    cancel = [-12*one] + [Poly() for _ in range(23)]
    for i, weight in zip(active, y, strict=True):
        a, r, b = rows[i]
        for j in range(78):
            if a[j] or r[j]:
                dual[j] = dual[j] - (a[j]*one + r[j]*s)*weight
        for j in range(24):
            if b[j]:
                cancel[j] = cancel[j] + b[j]*weight
    S = unpack(dual, 12, dual=True)
    def entry(i, j):
        return sum((G[i][l]*S[l][j] + S[i][l]*G[l][j] for l in range(12)), Poly())
    phi = [entry(i, j) for i, j in pack(12)] + [K*slacks[i] for i in active]
    phi += [K**2*z for z in cancel] + [K**2*(x[0]-one)]
    require(len(phi) == 152, 'equation inventory')
    return phi, G, S, slacks, y


def compare(expanded, at_center, K):
    """Tie constant and linear terms to the separate product-rule code."""
    phi, G, S, _, _ = expanded
    f0, J0, g0, s0 = at_center
    require([p.center() for p in phi] == f0, 'polynomial values')
    for p, row in zip(phi, J0, strict=True):
        require([p.get((j,), 0) for j in range(152)] == [K*v for v in row],
                'polynomial derivative')
    for M, ref in [(G, g0), (S, s0)]:
        require([[p.center() for p in row] for row in M] == ref, 'polynomial matrix')


def variations(p, scale, radius):
    """Return variation/radius, remainder/radius^2, Jacobian variation/radius,
    and a bound on the sum of absolute Hessian entries. Repetitions count.
    """
    a, b, c = p.norms(scale)
    return (a+radius*(b+radius*c), b+radius*c, 2*b+3*radius*c, 2*b+6*radius*c)


def derive(expanded, K, radius, active, g_minor, s_minor):
    """Return exact norm bounds, scalar center data and scaled center matrices."""
    phi, G, S, slacks, weights = expanded
    measures = [variations(p, K**3, radius) for p in phi]
    bounds = dict(zip(('Phi', 'remainder', 'Jacobian', 'Hessian'),
                      map(max, zip(*measures)), strict=True))
    scalars = {}
    def signed(name, p, scale):
        bounds[name] = variations(p, scale, radius)[0]
        scalars[name] = Q(p.center(), scale)
    for i, w in zip(active, weights, strict=True):
        signed(f'weight-{i}', w, K)
    for i, p in enumerate(slacks):
        if i not in active:
            signed(f'slack-{i}', p, K**2)
    for i in range(6, 12):
        signed(f'slope-{i}-star', G[i][i], K)
        for j in range(6, i):
            signed(f'slope-{i}-{j}', G[i][i]+G[j][j]-2*G[i][j], K)
    require(len(scalars) == 49+30+21, 'scalar inventory')
    total = [[K*G[i][j]+S[i][j] for j in range(12)] for i in range(12)]
    matrices = {}
    for name, M, indices, scale in [('G+S', total, range(12), K**2),
                                     ('Gram', G, g_minor, K),
                                     ('dual', S, s_minor, K**2)]:
        matrices[name] = ([[M[i][j].center() for j in indices] for i in indices], scale)
        bounds[name] = max(sum(variations(M[i][j], scale, radius)[0] for j in indices)
                           for i in indices)
    return bounds, scalars, matrices


def register(bounds):
    """Ceilings for comparison with a readable transcript, never inputs to proof."""
    return ''.join(f'{name} {-(-v.numerator // v.denominator)}\n'
                   for name, v in bounds.items())
