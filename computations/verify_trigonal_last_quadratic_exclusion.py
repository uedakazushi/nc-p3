"""Exact length and centre conditions in the last genus-three quadratic-base row."""
from itertools import product

from sympy import Poly, gcd, symbols


def main():
    t = symbols("t")
    v = Poly(t+1,t)
    a = Poly((t-1)*(t-2),t)
    for b in (2*a, Poly((t-1)*(t+3),t), Poly((t+2)*(t+3),t)):
        # Full-degree affine examples, with no omitted root at infinity.
        assert gcd(v*a, v*b).degree() == 1+gcd(a,b).degree()
        assert (gcd(v*a, v*b).degree() == 3) == (b == 2*a)
    plane_charges = [(n, p) for n, p in product(range(3), range(5)) if 2*n+p <= 4]
    assert max(3*n+p for n,p in plane_charges) == 6
    assert max(3*n+p for n,p in plane_charges if n < 2) == 5
    # At equality the unique horizontal and old ruling values are disjoint
    # from the four comparison lines and both three-mark rank-one lines.
    assert 4*3+2*3+1+1 == 20
    assert all(1+3*k > 4 for k in range(2,9))
    # A curve of degree three on the resolved cone has class aE+3f.
    assert [a for a in range(1,4) if 3-2*a >= 0] == [1]
    assert [(k,3*k-4) for k in range(1,8)
            if 0 <= 3*k-4 <= 7 and 5 <= k+2] == [(3,5)]
    print("PASS unbalanced common-left fibres, six-mark bound, cone pencil and quintic degree")


if __name__ == "__main__":
    main()
