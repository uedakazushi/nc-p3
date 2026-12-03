#!/usr/bin/env python3
"""Relative twisted-cubic Hilbert--Burch arithmetic and raw fibre operators.

The vector-bundle degrees below use fibrewise exactness and R^1 vanishing
proved geometrically in the manuscript. The polynomial checks distinguish
a saturated generic relation frame from the kernel after specialization.
"""
from itertools import combinations_with_replacement
from math import comb
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

PAIRS = list(combinations_with_replacement(range(4),2))


def symmetric_square(matrix):
    """Quadratic monomial column of A*x equals this matrix times that of x."""
    def coefficient(row, col):
        i,j = PAIRS[row]
        k,l = PAIRS[col]
        return matrix[i,k]*matrix[j,l] + (matrix[i,l]*matrix[j,k] if k != l else 0)
    return sp.Matrix(10,10,coefficient)


def zero(matrix):
    assert all(sp.expand(x)==0 for x in matrix)


def multiplication(matrix):
    # (s^3,s^2u,su^2,u^3): the second exponent of a product is i+j.
    old = sp.Matrix(7,10,lambda k,j: int(sum(PAIRS[j])==k))
    return old*symmetric_square(matrix).T


def coefficient_rows(quadrics,x):
    return sp.Matrix([[sp.Poly(q,*x).coeff_monomial(x[i]*x[j]) for i,j in PAIRS]
                      for q in quadrics])


def rr_and_hilbert_burch_degrees():
    for genus in (2,3):
        deg_v = 6-genus
        def sym_power(k):
            if k<0:
                return 0,0
            rank = comb(k+3,3)
            assert (rank*k)%4 == 0
            return rank, (rank*k//4)*deg_v
        def image(k):
            chi = 1+4*k*k+(5-genus)*k  # surface Riemann--Roch
            rank = 3*k+1
            return rank,chi-rank
        assert [image(k) for k in (1,2,3)] == [
            (4,6-genus),(7,20-2*genus),(10,42-3*genus)]
        sq_rank,sq_deg = sym_power(2)
        q_rank,q_deg = sq_rank-image(2)[0],sq_deg-image(2)[1]
        cu_rank,cu_deg = sym_power(3)
        j_rank,j_deg = cu_rank-image(3)[0],cu_deg-image(3)[1]
        syz_rank = 4*q_rank-j_rank
        syz_deg = 4*q_deg+q_rank*deg_v-j_deg
        assert (q_rank,syz_rank,q_deg,syz_deg)==(3,2,10-3*genus,10-3*genus)
        for k in range(9):
            r0,d0 = sym_power(k)
            r2,d2 = sym_power(k-2)
            r3,d3 = sym_power(k-3)
            assert (r0-q_rank*r2+syz_rank*r3,
                    d0-q_rank*d2-q_deg*r2+syz_rank*d3+syz_deg*r3) == image(k)


def universal_adjugate():
    # Verify the symmetric-square product identity on two fully generic
    # matrices and the adjugate identity on a fully generic 4x4 matrix.
    # Together they give Sym²(A)Sym²(adj A)=(det A)^2 I in both orders.
    A = sp.Matrix(4,4,sp.symbols('a0:16'))
    B = sp.Matrix(4,4,sp.symbols('b0:16'))
    zero(symmetric_square(A*B)-symmetric_square(A)*symmetric_square(B))
    adjugate = A.adjugate()
    scalar = A.det()*sp.eye(4)
    zero(A*adjugate-scalar)
    zero(adjugate*A-scalar)
    lam = sp.symbols('lam')
    zero(symmetric_square(lam*sp.eye(4))-lam**2*sp.eye(10))


def cubic_and_specialization():
    x = sp.symbols('A B C D')
    A,B,C,D = x
    s,u,tau = sp.symbols('s u tau')
    H = sp.Matrix([[C,D],[-B,-C],[A,B]])
    q = sp.Matrix([(-1)**i*H.extract([j for j in range(3) if j!=i],[0,1]).det()
                   for i in range(3)])
    zero(q.T*H)
    zero(q-sp.Matrix([A*C-B**2,A*D-B*C,B*D-C**2]))
    old = multiplication(sp.eye(4))
    old_frame = coefficient_rows(q,x)
    zero(old*old_frame.T)
    assert (old.rank(),old_frame.rank()) == (7,3)

    matrix = sp.diag(1,tau,1,1)
    raw = multiplication(matrix)
    assert (raw.shape,raw.rank(),raw.subs(tau,0).rank()) == ((7,10),7,6)
    f = matrix*sp.Matrix([s**3,s**2*u,s*u**2,u**3])
    exact = sp.Matrix(7,10,lambda k,j:
                      sp.Poly(f[PAIRS[j][0]]*f[PAIRS[j][1]],s,u)
                        .coeff_monomial(s**(6-k)*u**k))
    assert raw == exact
    transformed = old_frame*symmetric_square(matrix.adjugate())
    primitive = coefficient_rows((tau**2*A*C-B**2,tau*A*D-B*C,B*D-tau*C**2),x)
    zero(transformed-sp.diag(1,tau,tau)*primitive)
    zero(raw*primitive.T)
    selected = [PAIRS.index(pair) for pair in [(1,1),(1,2),(1,3)]]
    assert primitive[:,selected].det() == 1
    # The unit minor yields all polynomial relations by using those three
    # coordinates. At tau=0 there is an additional relation A*B.
    extra = coefficient_rows((A*B,),x)
    zero(raw.subs(tau,0)*extra.T)
    assert primitive.subs(tau,0).col_join(extra).rank() == 4
    assert f.subs(tau,0)[0]==s**3 and f.subs(tau,0)[3]==u**3


def check_simple_projection_lengths():
    x = sp.symbols('x0:4')
    a, b, c, d = x
    t = sp.symbols('t')
    cubic_ideals = [
        ((a*c - b**2, a*d - b*c, b*d - c**2), 1),
        ((a*c - b**2, b*d, c*d), 2),
    ]
    for quadrics, expected_length in cubic_ideals:
        basis = sp.groebner(quadrics, *x, order="lex")
        remainders = [basis.reduce(x[i]*x[j])[1] for i, j in PAIRS]
        rows = coefficient_rows(remainders, x).T
        raw = rows * symmetric_square(sp.diag(1, t, 1, 1))
        smith = smith_normal_form(raw, domain=sp.QQ.poly_ring(t))
        factors = [entry for entry in smith.diagonal() if entry != 0]
        assert len(factors) == 7
        degrees = sorted(sp.degree(factor, t) for factor in factors)
        assert degrees == [0]*(7-expected_length) + [1]*expected_length
        assert 5-sum(degrees) in (3, 4)


def check_multiple_determinant_zeros():
    a, b, c, d, t = sp.symbols('a b c d t')
    coordinates = (a, b, c, d)
    powers = [(1, 1), (1, 2), (1, 3), (2, 2)]
    # x,y give a free pencil on both fibres; z completes the plane projection.
    adapted = sp.Matrix([a+c, c-d, c, b])
    for fibre_ideal, plane_degree in [
        ((a*c-b**2, a*d-b*c, b*d-c**2), 3),
        ((a*c-b**2, b*d, c*d), 2),
    ]:
        basis = sp.groebner(fibre_ideal, *coordinates, order="lex")
        products = [basis.reduce(adapted[i]*adapted[j])[1] for i, j in PAIRS]
        raw = coefficient_rows(products, coordinates).T
        for first, second in powers:
            weighted = raw * symmetric_square(sp.diag(1, 1, t**first, t**second))
            smith = smith_normal_form(weighted, domain=sp.QQ.poly_ring(t))
            degree = sum(sp.degree(entry, t) for entry in smith.diagonal() if entry != 0)
            correction = (first, second) == (1, 3) and plane_degree == 3
            assert degree == 2*(first+second) - int(correction)
    # Smooth the chain of three lines via the three quadratic relations.
    # Leading products ac, ad, bd reduce to t^u b², t^(2u) bc, t^u c².
    original = [a, b, c, d]
    for order in range(1, 5):
        replace = {a*c:t**order*b*b, a*d:t**(2*order)*b*c, b*d:t**order*c*c}
        adapted = [a-c, b, d, c]
        rows = []
        for i, j in PAIRS:
            quad = sp.Poly(adapted[i]*adapted[j], *original)
            rows.append(sum(quad.coeff_monomial(m*n)*replace.get(m*n, m*n)
                            for m,n in combinations_with_replacement(original, 2)))
        raw = coefficient_rows(rows, original).T
        for k in range(1, 5):
            weighted = raw * symmetric_square(sp.diag(1, 1, 1, t**k))
            smith = smith_normal_form(weighted, domain=sp.QQ.poly_ring(t))
            factors = [entry for entry in smith.diagonal() if entry != 0]
            assert len(factors) == 7
            assert sum(sp.degree(entry,t) for entry in factors) == k+min(k,order)


if __name__=='__main__':
    rr_and_hilbert_burch_degrees()
    universal_adjugate()
    cubic_and_specialization()
    check_simple_projection_lengths()
    check_multiple_determinant_zeros()
    for genus, expected_count in [(2, 42), (3, 30)]:
        profiles = [t for t in combinations_with_replacement(range(1, 13), 3)
                    if 8 <= sum(t) <= 14-genus]
        assert len(profiles) == expected_count
        surviving = [t for t in profiles if t[0]+t[1] >= 4]
        assert len(surviving) == {2:32, 3:22}[genus]
    print("Smith defects, cyclic jets and exceptional (1,3) verified; degree envelopes 42 and 30, then 32 and 22 after the resultant bound.")
    print('Relative ranks and degrees, universal adjugate, and raw 7x10 specialization passed.')
