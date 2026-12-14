"""Degree and generic edge behavior from a rank-eight reflection pencil over Q.

Input: two independent symmetric matrices representing a (2,2) complete
intersection. Existence of a reflection window is not tested here.
"""
from itertools import combinations

import sympy as sp


def minors_gcd(m, size, s, t):
    subsets = list(combinations(range(4), size))
    d = sp.Poly(0, s, t, domain=sp.QQ)
    for k, rows in enumerate(subsets):
        for cols in subsets[k:]:
            d = d.gcd(sp.Poly(m.extract(rows, cols).det(), s, t, domain=sp.QQ))
            if d.total_degree() == 0 and not d.is_zero:
                return d
    return d


def degree_profile(a, b):
    """Return degree, generic finiteness, generic reduced finiteness, minor gcds."""
    assert a.shape == b.shape == (4, 4) and a == a.T and b == b.T
    s, t = sp.symbols("s t")
    m = s*a+t*b
    h2 = minors_gcd(m, 2, s, t)
    h3 = minors_gcd(m, 3, s, t)
    if h3.is_zero:
        return 6, False, False, h2, h3
    m2, m3 = h2.total_degree(), h3.total_degree()
    assert m2 in (0, 1) and m3 <= 3
    reduced = not m2 and h3.gcd(h3.diff(s)).gcd(h3.diff(t)).total_degree() == 0
    return 20-2*m3-4*m2, True, reduced, h2, h3


def verify():
    x, y, z, w = variables = sp.symbols("x y z w")
    cases = [
        (x*x+y*y+z*z+w*w, y*y+2*z*z+3*w*w, 20, True, True),
        (x*y, x*x+y*y+z*z+w*w, 18, True, True),
        (x*y, z*w, 16, True, True),
        (x*y, x*z+y*w, 16, True, False),
        (x*y, z*(x+y+z), 14, True, True),
        (x*y, x*z+y*y, 14, True, False),
        (x*x, y*y+z*z+w*w, 12, True, False),
        (x*x, y*z+x*w, 12, True, False),
        (x*x, y*z, 10, True, False),
        (x*x, y*y+x*z, 10, True, False),
        (x*x, y*y, 6, False, False),
    ]
    for f, g, degree, finite, reduced in cases:
        assert sp.gcd(f, g) == 1
        a, b = (sp.hessian(q, variables)/2 for q in (f, g))
        expected = (degree, finite, reduced)
        for p, q in [(a, b), (b, a), (a+2*b, a-b)]:
            result = degree_profile(p, q)
            assert result[:3] == expected, (f, g, result)
        print(f, g, expected)

    # Local multiplicity ten, using the first two quadrics from the proof.
    # Substitute a=tA, b=tB. In the free rank-four algebra on the four
    # directions, the determinant for the third equation has valuation ten.
    t, a, b = sp.symbols("t a b")
    alg = sp.groebner([a+b*b, b+a*a], a, b, order="lex")
    assert list(alg) == [a+b*b, b**4+b]
    assert sp.discriminant(b**4+b, b) != 0
    det = sp.resultant(b**4+b, t*t*b**4-t**4/4, b)
    assert min(k[0] for k in sp.Poly(det, t).monoms()) == 10
    print('PASS: degree profiles, changes of basis, and the multiplicity ten determinant')


if __name__ == '__main__':
    verify()
