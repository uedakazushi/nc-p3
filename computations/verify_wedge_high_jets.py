"""Length seven in space: exact initial maps and two-site obstructions."""
from itertools import combinations_with_replacement
from math import prod

from sympy import Matrix, Poly, symbols


x, y, z, w, t, s = symbols("x y z w t s")


def monomials(variables, degree):
    return [prod(v) for v in combinations_with_replacement(variables, degree)]


def initial_map(j):
    # P is a multiple of x. Q ranges over all quartics.
    terms = [x*f for f in monomials((x,y,z,w), 3)]
    terms += [t*f for f in monomials((x,y,z,w), 4)]
    root = -t*y - t**3*z - t**j*w
    images = [Poly(f.subs(x, root), t, y, z, w) for f in terms]
    rows = sorted({m for f in images for m in f.monoms() if m[0] < 7})
    mat = Matrix([[f.coeff_monomial(m) for f in images] for m in rows])
    assert mat.cols == 55
    pivots = mat.T.rref()[1]
    assert len(pivots) == 55
    det = mat.extract(pivots, range(55)).det()
    assert det
    print("Last contact, rows, maximal minor:", j, len(rows), det)


def sites():
    a, b, c, f, g, h, m, n, d, l, i, j, r, u, v = symbols("a b c f g h m n d l i j r u v")
    M = f*x + g*y + m
    N = a*x + b*y + n
    # z,w and the constant terms in x,y stand for arbitrary linear forms
    # in the complementary variables. Retain all possible x,y components.
    Z, W = z+i*y, w+j*x
    D, L = d+c*x, l+r*y
    root = -t*y - t**2*Z - t**3*(h+u*y) - t**4*(v+g*y)
    P = x*(x*W*D + y**2*L + x*y*M)
    Q = y*(x**2*D + y**2*L + x*y*N)
    p = Poly((P+t*Q).subs(x, root), t, y)
    assert p.coeff_monomial(t**2*y**2) == w*d-z*l
    assert p.coeff_monomial(t**3*y) == 2*w*d*z
    normal = {d: 0, l: 0, r: 1}
    P, Q = P.subs(normal), Q.subs(normal)
    assert p.coeff_monomial(t**2*y**3).subs(normal) == m-n-z
    assert (p.coeff_monomial(t**3*y**2).subs(normal) - z*(2*m-n)).expand() == 0
    assert p.coeff_monomial(t**4*y).subs(normal) == z**2*m
    q = Poly((Q+s*P).subs(y, -s*W-s**2*(h+u*x)), s, x)
    assert q.coeff_monomial(s**2*x) == w**2*n
    print("Two-site coefficients verified.")


if __name__ == "__main__":
    for j in (4, 5, 6):
        initial_map(j)
    sites()
