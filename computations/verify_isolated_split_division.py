"""Exact checks for the equianharmonic five-line algebra (Eq_5) in isolated_division*.tex.

Only Python's standard library is needed. The proof of the division-ring
statement uses the PBW theorem and dimension arguments in the manuscript.
This script checks the finite identities used there.
"""
from collections import defaultdict
from functools import cache
from itertools import product
from typing import NamedTuple


class Eisenstein(NamedTuple):
    """a + b*w with w^2 + w + 1 = 0."""
    a: int = 0
    b: int = 0

    def __add__(self, other):
        if isinstance(other, int):
            return Eisenstein(self.a + other, self.b)
        return Eisenstein(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Eisenstein(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            return Eisenstein(self.a * other, self.b * other)
        a, b = self
        c, d = other
        return Eisenstein(a*c - b*d, b*c + a*d - b*d)

    __rmul__ = __mul__

    def __bool__(self):
        return bool(self.a or self.b)

    def __pow__(self, n):
        assert n >= 0
        if not n:
            return ONE
        half = self ** (n // 2)
        return half * half * (self if n % 2 else 1)


ZERO, ONE, w = Eisenstein(), Eisenstein(1), Eisenstein(0, 1)
r = 1 - w
units = (ONE, w, w*w)
bits = range(2)


def matrix(rows):
    return tuple(tuple(ZERO + x for x in row) for row in rows)


def mul(left, right):
    return matrix([[sum(x*y for x, y in zip(row, col))
                    for col in zip(*right)] for row in left])


def kron(left, right):
    return matrix([[a*b for a in row for b in line] for row in left for line in right])


def adj(m):
    (a, b), (c, d) = m
    return matrix(((d, -b), (-c, a)))


def scale(c, m):
    return matrix([[c*x for x in row] for row in m])


def transpose(m):
    return matrix(zip(*m))


I = matrix(((1, 0), (0, 1)))
J = matrix(((0, 1), (-1, 0)))
H = matrix(((1, -1), (1, 0)))
swap = matrix(((0, 1), (1, 0)))
T = matrix(((1, w, -1, 0), (0, 0, w, 0),
            (0, -w*w, -1, 0), (0, w, -1, 1)))
S = matrix(((1, 1), (-w, -w*w)))
# Numerator after the change to the two quantum planes.
C = matrix(((1, w, w, w), (-1, -w, 2, -1),
            (1+w, 1+w, -1, 1+w), (w, w, w, 1)))


def check_edge():
    group = [mul(a, b) for a in (I, H, mul(H, H)) for b in (I, swap)]
    solutions = []
    for A, B in product(group, repeat=2):
        # The determinant of B is an irrelevant common factor here.
        M = mul(mul(kron(I, adj(B)), T), kron(A, I))
        R, D = mul(J, A), mul(J, B)

        def f(i, j, k, l):
            return M[2*i+j][2*k+l]

        def multiple(P, Q):
            Z = mul(P, adj(Q))
            return not Z[0][1] and not Z[1][0] and Z[0][0] == Z[1][1]

        for a, b in product(bits, repeat=2):
            X = matrix([[sum(R[i][j]*f(j, a, d, m)*f(i, m, c, b)
                             for i, j, m in product(bits, repeat=3))
                         for d in bits] for c in bits])
            Y = matrix([[sum(D[i][j]*f(a, i, m, c)*f(m, j, b, d)
                             for i, j, m in product(bits, repeat=3))
                         for d in bits] for c in bits])
            if not (multiple(X, R) and multiple(Y, D)):
                break
        else:
            solutions.append((A, B))
            U = M
    assert solutions == [(H, H)]
    assert mul(mul(transpose(S), mul(J, H)), S) == matrix(((0, 2+w), (1-w, 0)))
    K = kron(S, S)
    assert scale(r, mul(U, K)) == mul(K, C)
    print("36 transports, unique pair (H,H), quantum plane coefficients: OK")


# In each exchange of an X-letter (a,b) and a Y-letter (c,d), use C,
# omitting the common denominator r. The resulting powers of r are restored
# only when two full bihomogeneous expressions are compared.
@cache
def one_across(i, j, m):
    """X_i c^j d^(m-j) -> (number of c, final X index, coefficient)."""
    if not m:
        return ((0, i, ONE),)
    h = int(j == 0)
    out = defaultdict(Eisenstein)
    for kl, coeff in enumerate(C[2*i+h]):
        k, l = divmod(kl, 2)
        for v, t, u in one_across(k, j-1+h, m-1):
            out[v+1-l, t] += coeff*u*units[-v*l % 3]
    return tuple((v, t, u) for (v, t), u in out.items() if u)


@cache
def cross(k, n, j, m):
    """a^k b^(n-k) c^j d^(m-j), returning exponents of c and a after sorting."""
    if not n:
        return ((j, 0, ONE),)
    i = int(k < n)
    out = defaultdict(Eisenstein)
    for v, t, u in one_across(i, j, m):
        for a, b, d in cross(k-1+i, n-1, v, m):
            out[a, b+1-t] += u*d*units[-(n-1-b)*(1-t) % 3]
    return tuple((a, b, u) for (a, b), u in out.items() if u)


class Form:
    """Sorted monomials c^j d^(m-j) a^k b^(n-k), denominator r^e."""
    def __init__(self, m, n, coeffs, e=0):
        self.m, self.n, self.e = m, n, e
        self.data = {i: ZERO+x for i, x in coeffs.items() if x}
        assert all(0 <= j <= m and 0 <= k <= n for j, k in self.data)

    def __mul__(self, other):
        if not isinstance(other, Form):
            return Form(self.m, self.n, {i: x*other for i, x in self.data.items()}, self.e)
        out = defaultdict(Eisenstein)
        for (j, k), x in self.data.items():
            for (v, h), y in other.data.items():
                for a, b, u in cross(k, self.n, v, other.m):
                    q = units[(-(self.m-j)*a - (self.n-b)*h) % 3]
                    out[j+a, b+h] += x*y*u*q
        return Form(self.m + other.m, self.n + other.n, out,
                    self.e + other.e + self.n*other.m)

    def __add__(self, other):
        assert (self.m, self.n) == (other.m, other.n)
        out = defaultdict(Eisenstein)
        e = max(self.e, other.e)
        for term in (self, other):
            for i, x in term.data.items():
                out[i] += x*r**(e-term.e)
        return Form(self.m, self.n, out, e)

    def __pow__(self, n):
        assert n > 0
        return self if n == 1 else self * self**(n-1)

    def __eq__(self, other):
        return not (self + other*(-1)).data


def check_forms():
    a, b = [Form(0, 1, {(0, k): 1}) for k in (1, 0)]
    c, d = [Form(1, 0, {(j, 0): 1}) for j in (1, 0)]
    x, y = a+b, c+d
    s, t = a**3+b**3, c**3+d**3
    U, V = a*b**2, c**2*d

    def rows(array):
        return Form(len(array)-1, len(array[0])-1,
                    {(j, k): z for j, row in enumerate(array) for k, z in enumerate(row)})

    G = rows(((1, 1+w, -1-w), (2, 2+2*w, 1+w), (w, 2, 1)))
    W = rows(((-1-w, 0, 0, -1-w), (-2-2*w, 3+3*w, 3, 1+w), (1, 0, 0, 1)))
    assert x**3 == s and y**3 == t and x*y == y*x*w
    for u in (a, b, c, d):
        for z in (s, t, G):
            assert z*u == u*z
        for z in (U, V):
            assert u*z == z*u*(w*w if u is a or u is b else w)
    assert U*V == V*U and U**3 == a**3*b**6 and V**3 == c**6*d**3
    assert G**3 == s**2*t**2 + (t*V*U**2 + s*V**2*U)*27
    assert W*x == x*W and W*y == y*W
    assert W**3 == s**3*t**2 + s**2*V**2*U*27
    N = U*x*y
    assert N**3 == U**3*s*t and N*W == W*N*w
    assert N*x == x*N and N*y == y*N
    print("Cubic, quartic, quintic and ninth-degree identities: OK")


if __name__ == "__main__":
    check_edge()
    check_forms()
