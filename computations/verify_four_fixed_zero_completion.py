#!/usr/bin/env python3
"""Universal zero-completion stratum and rank-drop necessity, over Q.

The parameter domain is theta*(theta^2-1)*u*det(B) != 0.
This describes rank-six candidates, not their all-degree AS locus.
"""
import json
from itertools import combinations

import sympy as s

from verify_external_four_fixed_completion import (
    WORDS, INDEX, A, B, universal_cross_space)


def certificate():
    theta = s.Symbol('theta')
    entries = s.symbols('q:12')
    q = s.diag(s.Matrix([[entries[0], entries[1], entries[2]],
                        [entries[1], entries[3], entries[4]],
                        [entries[2], entries[4], entries[5]]]),
               s.Matrix([[entries[6], entries[7], entries[8]],
                         [entries[7], entries[9], entries[10]],
                         [entries[8], entries[10], entries[11]]]))
    edges = list(combinations(range(4), 2))
    h = [theta, 1, 1, 1, 1, theta]
    k = s.Matrix(16, 16, [s.LeviCivita(*word)*h[edges.index(
        tuple(sorted((word[0], word[2]))))] if len(set(word)) == 4
        else 0 for word in WORDS]).extract(A, B)
    cross, zeros = universal_cross_space()
    aa = k.T*q*k/4
    linear = s.linear_eq_to_matrix([aa[i, j] for i, j in zeros], entries)[0]
    u, b, c, d, z = s.symbols('u b c d z')
    block = s.Matrix([[u, 0, 0], [0, b, c], [0, c, d]])
    q0 = s.diag(-block, block)
    assert q0.det() == -u**2*(b*d-c**2)**2
    substitution = dict(zip(entries,
        [-u, 0, 0, -b, -c, -d, u, 0, 0, b, c, d]))
    assert linear*s.Matrix([substitution[t] for t in entries]) == s.zeros(9, 1)
    # Four independent solutions and a single unit 8-minor prove that this
    # is the ENTIRE kernel at every permitted theta, including theta^2=-1.
    pivot_columns = [0, 1, 2, 3, 4, 5, 7, 8]
    pivot_rows = [0, 1, 2, 4, 5, 6, 7, 8]
    minor = s.factor(linear.extract(pivot_rows, pivot_columns).det())
    assert s.expand(minor+theta**3*(theta**2-1)**2/65536) == 0
    # A polynomial nonzero kernel vector for the full 36-by-18 operator.
    z0 = s.Matrix([[0, 0, 0, 0, 0, 0],
                   [-d, c, 0, 0, 0, 0], [c, -b, 0, 0, 0, 0],
                   [0, 0, 0, 0, 0, 0],
                   [0, 0, d, 0, -c, 0], [0, 0, -c, 0, b, 0]])
    basis = s.Matrix.hstack(*(s.Matrix(list(v)) for v in cross))
    assert s.linsolve((basis, s.Matrix(list(z0)))) != s.EmptySet
    assert (k.T*q0*z0+z0.T*q0*k).applyfunc(s.expand) == s.zeros(6)
    assert s.factor(z0.extract([1, 2], [0, 1]).det()) == b*d-c**2
    aa0, bb0 = k.T*q0*k/4, z0.T*q0*z0
    assert all(s.expand(aa0[i, j]) == s.expand(bb0[i, j]) == 0
               for i, j in zeros)
    cc = k/2+z*z0
    ee = aa0+z*z*bb0
    assert (cc.T*q0*cc-ee).applyfunc(s.expand) == s.zeros(6)
    assert ((-k/2+z*z0).T*q0*(-k/2+z*z0)-ee).applyfunc(s.expand) == s.zeros(6)
    m = s.zeros(16)
    for rows, columns, data in [(A, A, q0.inv()), (A, B, cc),
                                 (B, A, cc.T), (B, B, ee)]:
        for i, row in enumerate(rows):
            for j, column in enumerate(columns):
                m[row, column] = data[i, j]
    n = s.Matrix(16, 16, [m[4*c0+b0, 4*a0+d0]
        for a0, b0, c0, d0 in WORDS])
    assert (n.extract(A, A)-q0.inv()).applyfunc(s.cancel) == s.zeros(6)
    assert (n.extract(A, B)-(-k/2+z*z0)).applyfunc(s.expand) == s.zeros(6)
    assert (n.extract(B, B)-ee).applyfunc(s.expand) == s.zeros(6)
    assert m == m.T
    assert all(m[4*word[0]+word[1], 4*word[2]+word[3]] == 0
               for word in WORDS
               if any(word[j] == word[(j+1) % 4] for j in range(4)))
    fibers = whole_fibers(q0, k, cross, zeros, z0, theta, u, b, c, d)
    return {'status': 'PASS', 'coefficient_ring': 'Q[theta,u,b,c,d,z]',
            'units': 'theta*(theta^2-1)*u*(b*d-c^2)',
            'zero_completion_base_dimension': 4,
            'exhaustive_linear_minor': str(minor),
            'Q_determinant': str(q0.det()),
            'nonzero_kernel_vector': True, 'whole_affine_line_of_completions': True,
            'whole_zero_base_fibers': fibers,
            'scope': 'Every geometric fiber over the zero-completion base is an affine line '
                     'or the exceptional affine plane. The manuscript proves its full AS '
                     'criterion and Ore membership from the exact relation comparison.'}


def whole_fibers(q, k, cross, zeros, zstar, theta, u, b, c, d):
    pairs = [(i, j) for i in range(6) for j in range(i, 6)]
    linear = s.Matrix.hstack(*(s.Matrix([(k.T*q*v+v.T*q*k)[i, j]
                                        for i, j in pairs]) for v in cross))
    rows_d = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 15, 16, 19]
    cols_d = list(range(17))
    rows_b = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 15, 16, 18, 19]
    cols_b = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 15, 16, 17]
    factor = 32*theta**3*u**5*(theta**2-1)**3*(b*d-c**2)**5
    for rows, cols, extra in [(rows_d, cols_d, d*d), (rows_b, cols_b, b*b)]:
        assert s.expand(linear.extract(rows, cols).det(method='domain-ge')
                        - factor*extra) == 0
    # The remaining stratum has b=d=0 and c a unit. Its kernel has dimension 2.
    qe = q.subs({b: 0, d: 0})
    le = linear.subs({b: 0, d: 0})
    rows_e = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 15, 16, 19]
    cols_e = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 15, 17]
    minor_e = 8*c**11*theta**3*u**5*(theta**2-1)**2
    assert s.expand(le.extract(rows_e, cols_e).det(method='domain-ge')-minor_e) == 0
    z0 = zstar.subs({b: 0, d: 0})/c
    z1 = s.Matrix([[0, 0, 0, -1, 0, -1], [0, 0, 0, 0, -1, 0],
                   [0, 0, -1, 0, 0, 0], [0, 0, 0, 1, 0, 1],
                   [0, 1, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0]])
    vmat = s.Matrix.hstack(*(s.Matrix(list(v)) for v in cross))
    for v in [z0, z1]:
        assert s.linsolve((vmat, s.Matrix(list(v)))) != s.EmptySet
        assert (k.T*qe*v+v.T*qe*k).applyfunc(s.expand) == s.zeros(6)
    assert z0[1, 1] == z1[5, 0] == 1 and z0[5, 0] == z1[1, 1] == 0
    r, h = s.symbols('r h')
    zz = r*z0+h*z1
    ee = k.T*qe*k/4+zz.T*qe*zz
    assert all(s.expand(ee[i, j]) == 0 for i, j in zeros)
    # Negative cyclicity identifies the canonical trace fold with the
    # untwisted four-vertex fold of the usual Ore presentation.
    mm = s.zeros(16)
    cc = k/2+zz
    for rows, cols, data in [(A, A, qe.inv()), (A, B, cc),
                             (B, A, cc.T), (B, B, ee)]:
        for i, row in enumerate(rows):
            for j, col in enumerate(cols):
                mm[row, col] = data[i, j]
    top = list(mm)
    assert all(s.expand(value+top[INDEX[word[1:]+word[:1]]]) == 0
               for word, value in zip(WORDS, top))

    def relations(qq, z):
        result = []
        for reverse, cc in [(False, k/2+z), (True, -k/2+z)]:
            rr = s.zeros(6, 16)
            for i in range(6):
                rr[i, A[i]] = 1
                for j in range(6):
                    rr[i, B[j]] = (qq*cc)[i, j]
            if reverse:
                rr = rr.extract([3, 4, 5, 0, 1, 2],
                                [4*(j % 4)+j//4 for j in range(16)])
            result.append(rr)
        assert (result[0]-result[1]).applyfunc(s.expand) == s.zeros(6, 16)
        return result[0]

    z = s.Symbol('z')
    line = relations(q, z*zstar)
    plane = relations(qe, zz)
    # The line's two-dimensional letter block has square -det(B).
    j = s.Matrix([[c, -b], [d, -c]])
    assert j*j == -(b*d-c*c)*s.eye(2)
    # Explicit coefficient identities used by the diagonalization argument.
    for i in range(2):
        assert s.expand(line[1+i, 4+2+i] - ((b*d-c*c)*z-theta*j[i, i]/2)) == 0
        assert s.expand(line[4+i, 4*(2+i)+1] - ((b*d-c*c)*z+theta*j[i, i]/2)) == 0
        for j0 in range(2):
            if j0 != i:
                assert s.expand(line[1+i, 4+2+j0]+theta*j[i, j0]/2) == 0
                assert s.expand(line[4+i, 4*(2+j0)+1]-theta*j[i, j0]/2) == 0
            assert s.expand(line[1+i, 4*(2+j0)+1]-j[i, j0]/2) == 0
            assert s.expand(line[4+i, 4+2+j0]+j[i, j0]/2) == 0
    for i in [0, 3]:
        assert line[i, 11] == -u/2 and line[i, 14] == u/2

    sigma = s.Matrix([[-(r-theta/2), c*(r*r-theta*theta/4-h*h+s.Rational(1, 4))],
                      [-1/c, r+theta/2]])/(h+s.Rational(1, 2))
    inverse = s.Matrix([[-(r+theta/2), c*(r*r-theta*theta/4-h*h+s.Rational(1, 4))],
                        [-1/c, r-theta/2]])/(h-s.Rational(1, 2))
    det = -(h-s.Rational(1, 2))/(h+s.Rational(1, 2))
    assert s.cancel(sigma.det()-det) == 0
    assert s.cancel(s.trace(sigma)-theta*(1+det)) == 0
    assert (sigma*inverse-s.eye(2)).applyfunc(s.cancel) == s.zeros(2)
    ore = s.zeros(6, 16)
    ore[0, 1], ore[0, 4] = 1, -1
    for row, letter, action in [(1, 2, sigma), (3, 3, inverse)]:
        for i in range(2):
            ore[row+i, 4*letter+i] = 1
            for j0 in range(2):
                ore[row+i, 4*j0+letter] = -action[i, j0]
    ore[5, 14], ore[5, 11] = 1, -det
    ore[5, 1] = 1/(u*(h+s.Rational(1, 2)))
    change = ore.extract(range(6), A)
    assert (ore-change*plane).applyfunc(s.cancel) == s.zeros(6, 16)
    assert s.cancel(change.det()+1/(c*c*u*(h-s.Rational(1, 2))
                                         *(h+s.Rational(1, 2))**2)) == 0
    # On the two excluded lines, a displayed relation is a nonzero pure tensor.
    for value, row, letter in [(s.Rational(1, 2), 2, 3),
                               (-s.Rational(1, 2), 1, 2)]:
        rr = plane[row, :].subs(h, value)
        assert rr[letter] == 1
        assert all(not s.expand(rr[j0]) for j0 in range(16)
                   if j0 not in [letter, 4+letter])
    return {'line_rank': 17, 'plane_rank': 16,
            'line_minor_common_factor': str(s.factor(factor)),
            'plane_minor': str(s.factor(minor_e)),
            'plane_kernel_dimension': 2, 'entire_plane_completes': True,
            'both_parities_same_relations': True,
            'plane_AS_condition': 'h^2 != 1/4',
            'line_all_AS_via_diagonalization': True,
            'exact_matrix_Ore_relation_comparison': True,
            'whole_plane_negative_cyclic': True,
            'theta5_torsion_obstruction': torsion_obstruction()}


def torsion_obstruction():
    """Exhaust all eigenvalue pairs of a matrix of order at most 16, over Q."""
    x = s.Symbol('x')
    checked, excluded = 0, []
    for order in range(1, 17):
        cyclotomic = s.Poly(s.cyclotomic_poly(order, x), x, domain=s.QQ)
        for i in range(order):
            for j in range(order):
                checked += 1
                relation = s.Poly(x**i+x**j-5*(1+x**(i+j)), x, domain=s.QQ)
                if relation.rem(cyclotomic).is_zero:
                    # These are exactly {1,-1}; det=-1 is impossible in the
                    # displayed Ore plane, since 1+det=1/(h+1/2).
                    assert order % 2 == 0 and sorted([i, j]) == [0, order//2]
                    assert s.Poly(1+x**(i+j), x, domain=s.QQ).rem(cyclotomic).is_zero
                    excluded.append([order, i, j])
    assert checked == 1496 and len(excluded) == 16
    return {'field': 'Q via cyclotomic remainders', 'all_pairs_checked': checked,
            'only_solutions': 'ordered pairs {1,-1}, with forbidden determinant -1',
            'admissible_pairs': 0,
            'scope': 'The manuscript supplies the s32-to-order<=16 argument. '
                     'This computation is exact and exhaustive, not a root approximation.'}


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
