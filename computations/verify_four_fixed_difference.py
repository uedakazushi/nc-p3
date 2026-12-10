#!/usr/bin/env python3
"""Universal four-fixed-point, positive-two-periodic difference calculation.

No external coefficients. The 48-coordinate space is generated from its
defining symmetries. Its opposite-antisymmetric difference has six
coefficients and three complementary-edge blocks. Nonzero coefficients
give the rank trichotomy 12/10/6 from three pair products. This does not
identify ambient components or infer AS regularity.
"""
from itertools import product, combinations
import json
import sympy as s


def certificate():
    words = list(product(range(4), repeat=4))
    reps = [q for q in words if q <= q[2:]+q[:2]
            and all(q[j] != q[(j+1) % 4] for j in range(4))]
    assert len(reps) == 48
    variables = s.symbols('v:48')
    def w(q):
        return (variables[reps.index(min(q, q[2:]+q[:2]))]
                if all(q[j] != q[(j+1) % 4] for j in range(4)) else s.S.Zero)
    diff = {q: w(q)-w((q[2], q[1], q[0], q[3])) for q in words}
    edges = list(combinations(range(4), 2))
    source_h = []
    for a, c in edges:
        b, d = (j for j in range(4) if j not in (a, c))
        source_h.append(diff[a, b, c, d]/s.LeviCivita(a, b, c, d))
    assert s.linear_eq_to_matrix(source_h, variables)[0].rank() == 6
    assert all(s.expand(diff[q] - (s.LeviCivita(*q)*source_h[
        edges.index(tuple(sorted((q[0], q[2]))))] if len(set(q)) == 4 else 0)) == 0
        for q in words)
    h = s.symbols('h01 h02 h03 h12 h13 h23', nonzero=True)
    def k(q):
        return (s.LeviCivita(*q)*h[edges.index(tuple(sorted((q[0], q[2]))))]
                if len(set(q)) == 4 else s.S.Zero)
    K = s.Matrix(16, 16, [k(q) for q in words])
    assert K == K.T
    x, y, z = h[0]*h[5], h[1]*h[4], h[2]*h[3]
    determinants = []
    for ab, expected in zip(((0, 1), (0, 2), (0, 3)), (y-z, x-z, x-y)):
        c, d = (j for j in range(4) if j not in ab)
        a, b = ab
        block = K[[4*a+b, 4*b+a], [4*c+d, 4*d+c]]
        det = s.factor(block.det())
        assert s.expand(det-expected) == 0
        determinants.append(str(det))
    theta = s.Symbol('theta', nonzero=True)
    normal = K.subs(dict(zip(h, (theta, 1, 1, 1, 1, theta))))
    assert normal.rank() == 10
    for edge in ((0, 1), (2, 3)):
        v = s.zeros(16, 1)
        a, b = edge
        v[4*a+b] = v[4*b+a] = 1
        assert normal*v == s.zeros(16, 1)
    return {'status': 'PASS', 'field': 'Q(h01,h02,h03,h12,h13,h23)',
            'positive_frame_dimension': 48, 'difference_dimension': 6,
            'all_256_difference_identities': True,
            'complementary_block_determinants': determinants,
            'ranks_for_nonzero_h': {'three_distinct_products': 12,
                'exactly_two_equal_products': 10, 'three_equal_products': 6},
            'normalized_rank_ten_kernel_on_off_diagonal_edges': ['01+10', '23+32'],
            'scope': 'Universal identities and linear ranks only; no component identification.'}


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
