#!/usr/bin/env python3
"""Universal zero-completion stratum and rank-drop necessity, over Q.

The parameter domain is theta*(theta^2-1)*u*det(B) != 0.
This describes rank-six candidates, not their all-degree AS locus.
"""
import json
from itertools import combinations

import sympy as s

from verify_external_four_fixed_completion import (
    WORDS, A, B, universal_cross_space)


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
    return {'status': 'PASS', 'coefficient_ring': 'Q[theta,u,b,c,d,z]',
            'units': 'theta*(theta^2-1)*u*(b*d-c^2)',
            'zero_completion_base_dimension': 4,
            'exhaustive_linear_minor': str(minor),
            'Q_determinant': str(q0.det()),
            'nonzero_kernel_vector': True, 'whole_affine_line_of_completions': True,
            'scope': 'All rank-six candidates in this frame satisfy rank(L)<=17. '
                     'The displayed line is not claimed to exhaust special fibers or to be all AS.'}


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
