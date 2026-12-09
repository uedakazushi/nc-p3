#!/usr/bin/env python3
"""Exact divisorial support in the normalized negative-two frame.

Builds the universal chart from public coefficients, solves the fixed eighteen
linear equations over Q(a,b,c,d,e,f,w,A,H), and computes the exact gcd of the
six remaining rational numerators. This certifies only divisorial support;
smaller components and excluded unit boundaries are not classified here.
"""
from itertools import combinations, product
import json
import sympy as sp
from flint import fmpq_mpoly_ctx, fmpq
from verify_negative_two_base import inverse_coordinates, neutral_base, frame_blocks, NEUTRAL
s = sp
VARIABLE_NAMES = ('a', 'b', 'c', 'd', 'e', 'f', 'w', 'A', 'H')
VARIABLES = sp.symbols(' '.join(VARIABLE_NAMES))
C = fmpq_mpoly_ctx.get(VARIABLE_NAMES)
zero, one = (C.constant(0), C.constant(1))

def linear_chart():
    z = sp.symbols('z:38')
    a, b, c, d, e, f, w, A, H = sp.symbols('a b c d e f w A H')
    tt = {(0, 1): a, (0, 2): b, (0, 3): c, (0, 4): w, (1, 4): d, (2, 4): e, (3, 4): f, (1, 2): (b * d - a * e) / w, (1, 3): (c * d - a * f) / w, (2, 3): (c * e - b * f) / w}
    vals = {z[j]: sp.S.One for j in (5, 7, 8, 9, 11, 16, 29)}
    vals.update({z[28]: A, z[37]: H})
    inv = inverse_coordinates(z, tt)
    x = {**vals, **{v: sp.factor(expr.subs(vals)) for v, expr in inv.items()}}
    U = neutral_base(z).subs(x)
    B, D, C = frame_blocks(z)
    D = D.subs(x)
    J = (1, 2, 5, 6)
    R = (0, 3, 4, 7, 8)
    KS = sp.Matrix([[-d / w, -e / w, -f / w], [1, 0, 0], [0, 1, 0], [0, 0, 1], [-a / w, -b / w, -c / w]])
    top = (-U.extract(J, J).inv() * U.extract(J, R) * KS).applyfunc(sp.factor)
    KU = sp.zeros(9, 3)
    for j in range(9):
        KU[j, :] = top[J.index(j), :] if j in J else KS[R.index(j), :]
    assert (U * KU).applyfunc(sp.factor) == sp.zeros(9, 3)
    DP = (0, 5, 6)
    DR = (1, 2, 3, 4, 7, 8)
    top = (-D.extract(range(3), DP).inv() * D.extract(range(3), DR)).applyfunc(sp.factor)
    KD = sp.zeros(9, 6)
    for j in range(9):
        KD[j, :] = top[DP.index(j), :] if j in DP else sp.eye(6)[DR.index(j), :]
    assert (D * KD).applyfunc(sp.factor) == sp.zeros(3, 6)
    ys = [z[j] for j in range(38) if j not in NEUTRAL]
    first = (B * KU).applyfunc(sp.factor)
    eqs = list(first)
    cc = (KD.T * C * KD).applyfunc(sp.factor)
    eqs += [cc[j, k] for j, k in combinations(range(6), 2)]
    LM, _ = sp.linear_eq_to_matrix(eqs, ys)
    return (LM, ys)

class Q:

    def __init__(self, n=zero, d=one):
        if not n:
            self.n, self.d = (zero, one)
            return
        g = n.gcd(d)
        n = n // g
        d = d // g
        lc = d.leading_coefficient()
        self.n, self.d = (n * (1 / lc), d * (1 / lc))

    @classmethod
    def raw(cls, n, d):
        q = object.__new__(cls)
        if not n:
            q.n, q.d = (zero, one)
            return q
        lc = d.leading_coefficient()
        q.n, q.d = (n * (1 / lc), d * (1 / lc))
        return q

    def __bool__(self):
        return bool(self.n)

    def __add__(self, o):
        if not self:
            return o
        if not o:
            return self
        g = self.d.gcd(o.d)
        a = self.d // g
        b = o.d // g
        n = self.n * b + o.n * a
        h = n.gcd(g)
        return Q.raw(n // h, a * (o.d // h))

    def __neg__(self):
        return Q.raw(-self.n, self.d)

    def __sub__(self, o):
        return self + -o

    def __mul__(self, o):
        if not self or not o:
            return Q()
        g = self.n.gcd(o.d)
        h = o.n.gcd(self.d)
        return Q.raw(self.n // g * (o.n // h), self.d // h * (o.d // g))

    def __truediv__(self, o):
        assert o
        if not self:
            return Q()
        g = self.n.gcd(o.n)
        h = self.d.gcd(o.d)
        return Q.raw(self.n // g * (o.d // h), self.d // h * (o.n // g))

    def size(self):
        return len(self.n) + len(self.d)

    def expr(self):
        return '(' + str(self.n) + ')/(' + str(self.d) + ')'

def poly(v):
    return C.from_dict({ex: fmpq(str(co)) for ex, co in s.Poly(v, *VARIABLES).terms()})

def rational(v):
    n, d = s.cancel(s.sympify(v)).as_numer_denom()
    return Q(poly(n), poly(d))

def certificate():
    symbolic, ys = linear_chart()
    L = [[rational(v) for v in row] for row in symbolic.tolist()]
    column = ys.index(sp.Symbol('z32'))
    others = [j for j in range(19) if j != column]
    equations = [{j: row[j] for j in others if row[j]} | {19: -row[column]} for row in L[:18]]
    active = set(others)
    triangular = {}
    for _ in range(18):
        candidates = []
        for i, row in enumerate(equations):
            entries = set(row) & active
            for j in entries:
                if row[j]:
                    count = sum((bool(r.get(j, Q())) for r in equations))
                    candidates.append(((len(entries) - 1) * (count - 1), row[j].size(), i, j))
        assert candidates
        _, _, i, j = min(candidates)
        row = equations.pop(i)
        triangular[j] = row
        active.remove(j)
        for other in equations:
            if j not in other or not other[j]:
                continue
            ratio = other[j] / row[j]
            for k, value in row.items():
                if k != j:
                    other[k] = other.get(k, Q()) - ratio * value
            other.pop(j)
    kernel = {column: Q(one)}
    for j, row in reversed(list(triangular.items())):
        value = row[19]
        for k, coefficient in row.items():
            if k not in (19, j) and coefficient:
                value = value - coefficient * kernel[k]
        kernel[j] = value / row[j]
    common = None
    for j, row in enumerate(L):
        value = Q()
        for k, coefficient in enumerate(row):
            value = value + coefficient * kernel[k]
        if j < 18:
            assert not value
        elif value:
            common = value.n if common is None else common.gcd(value.n)
    a, b, c, d, e, f, w, A, H = VARIABLES
    equation = (H + e + w) * (H * d - A * f) + A * H * (e + w)
    expected = poly(sp.expand(equation))
    assert common == expected
    pi = (1, 0, 3, 2)
    words = [v for v in product(range(4), repeat=4) if v < v[2:] + v[:2] and v[0] != v[1] and (v[2] != v[3]) and (v[2] != pi[v[1]]) and (v[0] != pi[v[3]])]
    weights = sp.Matrix([[int(a == j) + int(c == j) for j in range(4)] + [int(b == j) + int(d == j) for j in range(4)] for a, b, c, d in words])
    normalized = (5, 7, 8, 9, 11, 16, 29)
    assert weights[list(normalized), :].rank() == 7
    assert sp.expand(equation - (H + e + w) * (H * d - A * f + A * H) + A * H ** 2) == 0
    assert sp.factor(equation.subs(f, H * d / A + H * (e + w) / (H + e + w))) == 0
    return {'status': 'PASS', 'coefficient_field': 'Q(a,b,c,d,e,f,w,A,H)', 'physical_normalized_indices': normalized, 'physical_character_rank': 7, 'linear_map_shape': [24, 19], 'solved_rows': list(range(18)), 'normalized_kernel_coordinate': 'z32=1', 'all_first_eighteen_residuals_zero': True, 'exact_gcd_of_six_remaining_numerators': str(sp.expand(equation)), 'rational_hypersurface_parameter': 'f=H*d/A+H*(e+w)/(H+e+w)', 'scope': 'Unique divisorial support on the stated unit chart. Quadratic residuals and merger of the signed I components use the separate dimension/density proof. No classification of lower-dimensional or excluded strata, and no I/Walsh identification.'}
if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
