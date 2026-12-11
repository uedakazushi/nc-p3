"""Exact cyclic-five CI family with ten double point pairs at s=-4.

All-degree AS regularity follows from the regular quadratic CI proof in the
manuscript. The numerical certificate independently reconstructs the actual
finite edge and differentiates its primitive characteristic polynomial.
"""
import json
from itertools import combinations

import sympy as sp

from verify_finite_edge_primitive_tangent import primitive_tangent_data
from verify_no_simple_normal_differential import normal_differential


def relations(parameter):
    r = sp.zeros(6, 16)
    for k, (i, j) in enumerate([(0, 3), (1, 2), (1, 3), (2, 3), (0, 1), (0, 2)]):
        r[k, 4*i+j] = r[k, 4*j+i] = 1
    r[2, 10] = r[3, 0] = r[4, 15] = 1
    r[5, 5] = parameter
    return r


def main():
    s, u, v, w, h = sp.symbols('s u v w h')
    matrix = sp.Matrix([[2*u, -v, -s*w, 0], [-v, 2*w, 0, -1],
                        [-s*w, 0, 2, -u], [0, -1, -u, 2*v]])
    center = [1, 2]
    outside = [0, 3]
    schur = matrix.extract(outside, outside)-matrix.extract(outside, center)*matrix.extract(center, center).inv()*matrix.extract(center, outside)
    expected = sp.Matrix([[4*u*w-v*v-s*s*w**3, -v-s*u*w*w],
                          [-v-s*u*w*w, 4*v*w-1-u*u*w]])/(2*w)
    assert sp.simplify(schur-expected) == sp.zeros(2)
    # The two separated equations give the whole rank-two chart over s != 0.
    groebner = sp.groebner([s**3*w**5+1, s**3*h**2-4*s*h-1], h, w, domain=sp.QQ.frac_field(s))
    substitution = {u: h/w**3, v: -s*h/w}
    for rows in combinations(range(4), 3):
        for cols in combinations(range(4), 3):
            value = sp.cancel(matrix.extract(rows, cols).det().subs(substitution))
            numerator, _ = sp.fraction(value)
            assert groebner.reduce(numerator)[1] == 0
    assert sp.expand(sp.discriminant(s**3*h**2-4*s*h-1, h)-4*s*s*(s+4)) == 0
    assert sp.factor((s**3*h**2-4*s*h-1).subs(s, -4)) == -(8*h-1)**2
    assert sp.factor((s**3*w**5+1).subs(s, -4)) == 1-64*w**5
    # Verify the boundary-chart exclusion identities used in the proof.
    aa, bb, cc, dd = sp.symbols('aa bb cc dd')
    homogeneous = sp.Matrix([[2*bb, -cc, -s*dd, 0], [-cc, 2*dd, 0, -aa],
                             [-s*dd, 0, 2*aa, -bb], [0, -aa, -bb, 2*cc]])
    assert homogeneous.extract([0, 1, 2], [0, 1, 2]).det().subs(aa, 0) == -2*s*s*dd**3
    assert homogeneous.extract([0, 1, 3], [0, 1, 3]).det().subs({aa: 0, dd: 0}) == -2*cc**3
    assert homogeneous.extract([0, 2, 3], [0, 2, 3]).det().subs({aa: 0, dd: 0, cc: 0}) == -2*bb**3
    assert homogeneous.extract([1, 2, 3], [1, 2, 3]).det().subs(dd, 0) == -2*aa**3
    dr = sp.zeros(6, 16)
    dr[5, 5] = 1
    data = primitive_tangent_data(relations(-4), [1, 3, 9, 27], [1, 4, 16, 64], [dr])
    p = data['polynomial']
    factors = p.sqf_list()[1]
    assert len(factors) == 1 and factors[0][0].degree() == 10 and factors[0][1] == 2
    normal = normal_differential(p)
    pulled_back = normal['matrix']*data['coefficient_derivative']
    assert normal['rank'] == 10 and pulled_back.to_DM().rank() == 1
    print(json.dumps({'status': 'PASS', 'field': 'QQ and QQ(s)',
                      'universal_rank_two_schur_reduction': 'PASS',
                      'all_boundary_charts_excluded_for_s_nonzero': 'PASS',
                      'rank_two_discriminant': '4*s^2*(s+4)',
                      'actual_edge_at_minus_four': {'length': 20, 'support': 10,
                                                    'local_lengths': [2]*10,
                                                    'simple_points': 0},
                      'coefficient_normal_rank': 10,
                      'actual_family_normal_rank': 1,
                      'all_degree_as_input': 'regular quadratic CI proof, not a finite-degree extrapolation',
                      'new_or_all_as_components_classified': False}))


if __name__ == '__main__':
    main()
