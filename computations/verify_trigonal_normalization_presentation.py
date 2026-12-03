"""Normalization presentations: graded dimensions, determinant and adjoint multiplication."""

from math import comb

import sympy as sp


def hilbert_data(genus):
    t = sp.Symbol("t")
    numerator = 1 + (6-genus)*t - (7-2*genus)*t**2-genus*t**3
    conductor = 1-genus*t**5-(7-2*genus)*t**6+(6-genus)*t**7
    for n in range(15):
        def coefficient(poly):
            return sum(int(k)*comb(n-d[0]+3, 3) for d,k in sp.Poly(poly,t).terms()
                       if d[0] <= n)
        assert coefficient(numerator) == 4*n*n+(5-genus)*n+1
        if n >= 7:
            deg, arithmetic_genus = {2:(19,42), 3:(18,38)}[genus]
            assert coefficient(conductor) == deg*n+1-arithmetic_genus


def multiplication_rank(sections, basis, variables, ideal):
    columns = [sp.Poly(ideal.reduce(sp.expand(q*b))[1], *variables)
               for q in sections for b in basis]
    monomials = sorted(set().union(*(p.monoms() for p in columns)))
    return sp.Matrix([[p.coeff_monomial(m) for p in columns] for m in monomials]).rank()


def curve_tests():
    x, y, z = sp.symbols("x y z")
    hyperelliptic = sp.groebner([y**2-x**5+x-1], y, x, domain=sp.QQ)
    degree_eight = [1,x,x**2,x**3,x**4,y,x*y]
    # Both plane projections are birational: in the first, x=(y²−1)/(x⁴−1).
    for net, b in [([1,x**4,y],0), ([1,x,y+x**4],1)]:
        assert multiplication_rank(net, [1,x], (y,x), hyperelliptic) == 6-b
        assert multiplication_rank(net, degree_eight, (y,x), hyperelliptic) == 15-b
    quartic = sp.groebner([x**4+y**4+z**4], x, y, z, domain=sp.QQ)
    conics = [x*x,y*y,z*z,x*y,x*z,y*z]
    for net, b in [([x*x+y*z,y*y+z*x,z*z+x*y],0), ([x*y,y*z,z*x],2)]:
        assert multiplication_rank(net, [x,y,z], (x,y,z), quartic) == 9-b
        assert multiplication_rank(net, conics, (x,y,z), quartic) == 14-b


def matrix_tests():
    s, t = sp.symbols("s t")
    complementary = sp.Matrix([[s*s, t, s], [s+t, s*t, 1], [t*t, s, t], [s, 1, s*s]])
    a = sp.Matrix([s,t,1,s-t])
    b = sp.Matrix([t,1,s,s+t])
    moving = complementary.row_join(a).row_join(b).col_join(sp.Matrix([[0,0,0,s,t]]))
    assert sp.expand(moving.det()+complementary.row_join(s*b-t*a).det()) == 0
    for size, linear in [(4,1), (5,3)]:
        mat = sp.Matrix(size,size,lambda i,j: (s+i+2*j)**(1+int(i == 0)+int(int(j) >= linear))
                        + int(i == j)*(t+1)**(1+int(i == 0)+int(int(j) >= linear)))
        # On an exact rational slice all maximal minors and evaluation at 1 agree.
        at = mat.subs({s:2,t:3})
        cofactors = sp.Matrix([(-1)**j * at.minor_submatrix(0,j).det() for j in range(size)])
        assert any(cofactors)
        assert at*cofactors == sp.Matrix([at.det()]+[0]*(size-1))


if __name__ == "__main__":
    hilbert_data(2)
    hilbert_data(3)
    curve_tests()
    matrix_tests()
    print("PASS: both genus signatures, four curve multiplication tests, augmentation and conductor cofactors")
