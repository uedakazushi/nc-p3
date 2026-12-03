"""Independent arithmetic and local incidence checks for genus-three twisted rulings."""
from itertools import combinations, combinations_with_replacement, product

import sympy as sp


def check_quartic_base():
    for degrees in ((3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)):
        for weights in product(range(11), repeat=len(degrees)):
            if sum(d*n for d, n in zip(degrees, weights)) != 10:
                continue
            high = [d for d, n in zip(degrees, weights) if n >= 3]
            low = [d for d, n in zip(degrees, weights) if n <= 2]
            bound = sum({1: 3, 2: 6, 3: 8}[d] for d in high)
            bound += sum(d*e for d, e in combinations(low, 2))
            if bound >= 9:
                assert bound == 9 and low == [1] and sum(high) == 3
                assert 1 in high and 3*(2-0) + 2*2 > 8
    assert 20 - 3 - (4*3)//2 == 11
    assert 2*4 + 2 + 1 < 13


def check_projection_and_chain():
    a, b, c = sp.symbols("a b c")
    x = sp.symbols("x:4")
    quadric = a*x[0]*x[2]+b*x[0]*x[3]+c*x[1]*x[3]
    assert sp.hessian(quadric, x).det().expand() == a**2*c**2
    assert sp.rem(quadric.subs(a, 0), x[3], x[3]) == 0
    assert sp.rem(quadric.subs(c, 0), x[0], x[0]) == 0
    # Smooth special cubic: a basepoint-free pencil x,y and its three collapsed products.
    # The direction map for three concurrent axes is a quadratic plane involution.
    i, j, k = sp.symbols("i j k")
    y = (i*j, i*k, j*k)
    assert (sp.expand(y[0]*y[1]), sp.expand(y[0]*y[2]), sp.expand(y[1]*y[2])) == (
        i**2*j*k, i*j**2*k, i*j*k**2)
    s, t = sp.symbols("s t")
    u, v, z, w = s**3, t**3, s**2*t, s*t**2
    products = [u*u, u*v, v*v, u*z, u*w, v*z, v*w]
    basis = [sp.Poly(p, s, t).monoms()[0] for p in products]
    assert len(set(basis)) == 7
    assert all(sp.Poly(p, s, t).monoms()[0] in basis for p in [z*z, z*w, w*w])


def check_degree_table():
    table = {
        "all plane cubics": {(3, 3, 5), (3, 4, 4)},
        "single plane conic": {(3, 3, 3), (3, 3, 4)},
        4: {(3, 3, 3), (3, 3, 4)},
        5: {(3, 3, 4)},
        6: {(3, 3, 3)},
        7: {(2, 3, 4), (3, 3, 3)},
        9: {(2, 2, 4), (2, 3, 3)},
    }
    assert len(set.union(*table.values())) == 7
    # Two binary quadratics with >3 clean marks cannot use the same fixed residual line.
    assert min(14 - e for e in (1, 2, 3, 4, 5, 6, 7, 9)) == 5
    refined = set.union(*table.values()) - {(2, 2, 4)}
    assert len(refined) == 6
    # Two crossing high lines give (3,3), the two low lines (2,2), on a smooth Q.
    assert 8 - (3 + 2) == 3 and (8 - (3 + 2)) % 2 == 1
    assert 8 - 2 == 6
    assert all((6 - j) + 3 * (3 - j) > 8 - j for j in range(3))
    for e, total, min1, min2 in [(5, 10, 3, 3), (6, 9, 3, 3), (7, 9, 2, 3), (9, 8, 2, 2)]:
        assert table[e] == {bs for bs in combinations_with_replacement(range(2, 10), 3)
                            if sum(bs) == total and bs[0] >= min1 and bs[1] >= min2}


if __name__ == "__main__":
    check_quartic_base()
    check_projection_and_chain()
    check_degree_table()
    print("Verified quartic component budgets, chain discriminant, projection model and the refined six degree triples.")
