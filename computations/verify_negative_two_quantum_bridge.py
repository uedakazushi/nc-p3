#!/usr/bin/env python3
"""Exact rational bridge from the I frame divisor to the quantum fiber.

Only public universal frame coefficients are used. The coefficient field is
Q(i)(h), i^2=-1. All linear/quadratic identities and the removable limits are
checked exactly. All-degree flatness/AS and component identity use the separate
good-reduction and five-center arguments in the manuscript.
"""

from itertools import combinations, product
import json

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_negative_two_base import (
    NEUTRAL, frame_blocks, inverse_coordinates, neutral_base,
)


def divisor(z):
    u = z[16]*z[6]-z[17]*z[5]
    return (z[11]*z[21]-z[30]*z[8])*(u+z[37]*z[7])+z[28]*z[9]*u


def certificate():
    z = sp.symbols('z:38')
    h = sp.Symbol('h')
    field = sp.QQ_I.frac_field(h)

    def coefficient(v):
        n, d = sp.cancel(v).as_numer_denom()
        return field.from_sympy(n)/field.from_sympy(d)

    def reduced(v):
        return field.to_sympy(coefficient(v))

    def matrix(m):
        return DomainMatrix([[coefficient(v) for v in row] for row in m.tolist()], m.shape, field)

    def at_zero(v):
        n, d = field.to_sympy(v).as_numer_denom()
        assert sp.expand(d.subs(h, 0)) != 0
        return sp.simplify(n.subs(h, 0)/d.subs(h, 0))

    # The polynomial is a physical semi-invariant, and on the seven-unit
    # normalization H*Psi equals the previously certified normalized Phi.
    pi = (1, 0, 3, 2)
    words = [w for w in product(range(4), repeat=4)
             if w < w[2:]+w[:2] and w[0] != w[1] and w[2] != w[3]
             and w[2] != pi[w[1]] and w[0] != pi[w[3]]]
    weights = [tuple([int(a == j)+int(c == j) for j in range(4)]
                     + [int(b == j)+int(d == j) for j in range(4)])
               for a, b, c, d in words]
    monomial_weights = {
        tuple(sum(n*weights[j][k] for j, n in enumerate(ex)) for k in range(8))
        for ex, _ in sp.Poly(divisor(z), *z).terms()
    }
    assert len(monomial_weights) == 1
    a, b, c, d, e, f, w, A, H = sp.symbols('a b c d e f w A H')
    t = {(0, 1): a, (0, 2): b, (0, 3): c, (0, 4): w,
         (1, 4): d, (2, 4): e, (3, 4): f,
         (1, 2): (b*d-a*e)/w, (1, 3): (c*d-a*f)/w, (2, 3): (c*e-b*f)/w}
    normalized = {z[j]: 1 for j in (5, 7, 8, 9, 11, 16, 29)}
    normalized.update({z[28]: A, z[37]: H})
    normalized.update({v: expr.subs(normalized) for v, expr in inverse_coordinates(z, t).items()})
    phi = (H+e+w)*(H*d-A*f)+A*H*(e+w)
    assert sp.factor(H*divisor(z).subs(normalized)-phi) == 0

    # Explicit univariate base curve. All remaining neutral coefficients
    # are obtained by the public, mutually inverse Grassmann coordinates.
    free = {z[5]: h, z[8]: h, z[29]: h**2,
            z[7]: 2-2*sp.I, z[9]: -2-2*sp.I, z[11]: -4*sp.I,
            z[16]: -4*sp.I, z[28]: -2-2*sp.I, z[37]: -2+2*sp.I}
    d = (h**4-16*h**2+128)/(4*(8-h**2))
    t = {(0, 1): h, (0, 2): h, (0, 3): h, (0, 4): sp.Integer(4),
         (1, 4): d, (2, 4): h, (3, 4): h,
         (1, 2): h*(d-h)/4, (1, 3): h*(d-h)/4, (2, 3): 0}
    x = {**free, **{v: reduced(expr.subs(free)) for v, expr in inverse_coordinates(z, t).items()}}
    assert coefficient(divisor(z).subs(x)) == 0
    U = neutral_base(z).subs(x).applyfunc(reduced)
    B, D, C = frame_blocks(z)
    D = D.subs(x).applyfunc(reduced)
    J, R = (1, 2, 5, 6), (0, 3, 4, 7, 8)
    KS = sp.Matrix([[-d/4, -h/4, -h/4], [1, 0, 0], [0, 1, 0],
                    [0, 0, 1], [-h/4, -h/4, -h/4]])
    top = (-U.extract(J, J).inv()*U.extract(J, R)*KS).applyfunc(reduced)
    KU = sp.zeros(9, 3)
    for j in range(9):
        KU[j, :] = top[J.index(j), :] if j in J else KS[R.index(j), :]
    DP, DR = (0, 5, 6), (1, 2, 3, 4, 7, 8)
    top = (-D.extract(range(3), DP).inv()*D.extract(range(3), DR)).applyfunc(reduced)
    KD = sp.zeros(9, 6)
    for j in range(9):
        KD[j, :] = top[DP.index(j), :] if j in DP else sp.eye(6)[DR.index(j), :]
    assert matrix(U*KU).is_zero_matrix and matrix(D*KD).is_zero_matrix
    ys = [z[j] for j in range(38) if j not in NEUTRAL]
    cc = KD.T*C*KD
    symbolic, _ = sp.linear_eq_to_matrix(
        list(B*KU)+[cc[j, k] for j, k in combinations(range(6), 2)], ys)
    L = matrix(symbolic)
    column = ys.index(z[32])
    others = [j for j in range(19) if j != column]
    N = L.extract(range(18), others)
    numerator, denominator = N.solve_den(-L.extract(range(18), [column]))
    values = [field.zero]*19
    values[column] = field.one
    for k, j in enumerate(others):
        values[j] = numerator.to_list()[k][0]/denominator
    assert (L*DomainMatrix([[v] for v in values], (19, 1), field)).is_zero_matrix

    # Direct verification of all three remaining quadratic constraints.
    chosen = (0, 1, 2, 5, 6, 8)
    ba = DomainMatrix([
        [sum((coefficient(sp.diff(B[a, j],v))*val for v, val in zip(ys, values)), field.zero)
         for j in chosen] for a in range(3)], (3, 6), field)
    assert (ba*matrix(U.extract(chosen, chosen)).inv()*ba.transpose()).is_zero_matrix

    limits = {v: at_zero(coefficient(expr)) for v, expr in x.items()}
    limits.update({v: at_zero(val) for v, val in zip(ys, values)})
    expected = dict.fromkeys(z, sp.S.Zero)
    expected.update({z[j]: v for j, v in zip(
        (6, 7, 9, 11, 16, 21, 28, 37),
        (4, 2-2*sp.I, -2-2*sp.I, -4*sp.I, -4*sp.I, 4, -2-2*sp.I, -2+2*sp.I))})
    expected.update({z[4]: 1-sp.I, z[19]: 1-sp.I, z[15]: 1, z[32]: 1,
                     z[22]: sp.I, z[23]: -1-sp.I, z[25]: -1-sp.I,
                     z[27]: -sp.I, z[36]: 16*sp.I})
    assert limits == expected
    assert limits[z[32]]*limits[z[4]]*limits[z[7]]*limits[z[11]]*limits[z[28]] != 0
    assert all(coefficient(x[z[j]]) != 0 for j in (5, 7, 8, 9, 11, 16, 29))

    even, odd = (-1, -1, 0, 0), (0, 0, 1, 1)
    contraction = [even[a]+odd[b]+even[c]+odd[d] for a, b, c, d in words]
    assert min(contraction) >= -2 and max(contraction) <= 2 and contraction[36] == 2
    assert all(contraction[j] == 0 for j in range(38) if expected[z[j]] and j != 36)
    return {
        'status': 'PASS', 'coefficient_field': 'Q(i)(h), i^2=-1',
        'semi_invariant_weight': list(next(iter(monomial_weights))),
        'normalization_identity': 'H*Psi=Phi',
        'base_curve': 'z5=z8=h,z29=h^2; a=b=c=e=f=h,w=4,d=(h^4-16*h^2+128)/(4*(8-h^2))',
        'linear_equations_verified': 24, 'quadratic_equations_verified': 3,
        'selected_eighteen_minor_invertible_over_function_field': True,
        'all_thirty_eight_coordinates_regular_at_zero': True,
        'quantum_fiber_limit_r_s_t_v': ['1', '0', '0', '16*i'],
        'physical_contraction_weight_bounds': [-2, 2],
        'direct_quantum_arc': 'Apply the physical contraction at tau to the curve at h=tau^3; limit is q_(r=1).',
        'scope': 'Exact rational identities and valid special fiber. All-degree flatness/AS and I/Walsh equality use the separate manuscript proof. No full-component classification.',
    }


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
