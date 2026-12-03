#!/usr/bin/env python3
"""Universal quartic frames on every residual cuspidal infinity stratum.

2026-12-03 / v1.  Scope: r=g12=1, tau*(tau-1)!=0, one finite root
h=tau^2*H plus one simple infinite root.  Four closed strata retain all
allowed parameters, including H=0 and every intersection of the strata.
The input operator is rebuilt from the original five sections; no cache,
numerical specialization or generic-kernel specialization is used.
Seven, nine, nine and eleven polynomial quartics have distinguished
coefficient minors that are units on the entire respective strata.
Only these uniform LOWER bounds on dim I4 are used in the proof.
The generic exact dimensions are not asserted on special fibres.
"""
from __future__ import annotations
import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_nontriangular_infinite_source as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel

PIVOT_PAIRS = {'conic': [[4, 0], [41, 2], [3, 1], [8, 3], [2, 5], [7, 7], [54, 4], [13, 6], [19, 10], [26, 9], [1, 15], [6, 17],
           [66, 11], [12, 16], [18, 12], [25, 8], [32, 13], [39, 25], [53, 26], [0, 35], [5, 37], [76, 14],
           [11, 36], [17, 22], [24, 18], [71, 21], [31, 23], [38, 29], [45, 27], [52, 55], [59, 56], [16, 42],
           [84, 30], [23, 38], [30, 31], [37, 28], [44, 32], [51, 24], [58, 33], [64, 57], [75, 59], [29, 51],
           [90, 34], [36, 43], [43, 52], [50, 44], [57, 53], [63, 50], [69, 63], [74, 60], [94, 64], [42, 65],
           [49, 61], [56, 66], [62, 62], [68, 67], [73, 54], [78, 68], [96, 69], [61, 48], [72, 49]],
 'conic_line': [[4, 0], [41, 2], [3, 1], [8, 3], [2, 5], [7, 7], [54, 4], [13, 6], [19, 10], [26, 9], [1, 15],
                [6, 17], [66, 11], [12, 16], [18, 12], [25, 8], [32, 13], [39, 25], [53, 26], [0, 35], [5, 37],
                [76, 14], [11, 36], [17, 22], [24, 18], [71, 21], [31, 23], [38, 29], [45, 19], [52, 55], [59, 56],
                [16, 42], [84, 30], [23, 38], [30, 31], [37, 28], [44, 32], [51, 24], [58, 33], [64, 57], [75, 59],
                [29, 51], [90, 34], [36, 43], [43, 52], [50, 44], [57, 53], [63, 50], [69, 63], [74, 60], [94, 64],
                [42, 65], [49, 61], [56, 66], [62, 62], [68, 67], [73, 54], [78, 68], [88, 69]],
 'line': [[4, 0], [41, 2], [3, 1], [8, 3], [2, 5], [7, 7], [54, 4], [13, 6], [19, 10], [26, 9], [1, 15], [6, 17],
          [66, 11], [12, 16], [18, 12], [25, 8], [32, 13], [39, 25], [53, 26], [0, 35], [5, 37], [76, 14],
          [11, 36], [17, 22], [24, 18], [71, 29], [31, 23], [38, 21], [45, 27], [52, 55], [59, 56], [65, 19],
          [16, 42], [84, 30], [23, 38], [30, 31], [37, 28], [51, 24], [44, 32], [58, 33], [64, 57], [75, 59],
          [29, 51], [90, 34], [36, 43], [43, 52], [50, 44], [57, 53], [63, 50], [69, 63], [74, 60], [79, 47],
          [94, 64], [42, 65], [49, 61], [56, 66], [73, 54], [78, 68], [62, 62], [68, 67], [96, 69], [61, 48],
          [72, 49]],
 'two_lines': [[4, 0], [41, 2], [3, 1], [8, 3], [2, 5], [7, 7], [54, 4], [13, 6], [19, 10], [26, 9], [1, 15],
               [6, 17], [66, 11], [12, 16], [18, 12], [25, 8], [32, 13], [39, 25], [53, 26], [0, 35], [5, 37],
               [76, 14], [11, 36], [17, 22], [24, 18], [71, 29], [31, 23], [38, 21], [45, 27], [52, 55], [59, 56],
               [16, 42], [84, 30], [23, 38], [30, 31], [37, 28], [44, 32], [51, 24], [58, 33], [64, 57], [75, 59],
               [29, 51], [90, 34], [36, 43], [43, 52], [50, 44], [57, 53], [63, 50], [69, 63], [74, 60], [94, 64],
               [42, 65], [49, 61], [56, 66], [62, 62], [68, 67], [73, 54], [78, 68], [96, 69], [61, 48],
               [72, 49]]}

H = sp.Symbol('H')
BRANCHES = ('line', 'two_lines', 'conic', 'conic_line')


def stratum_data(branch):
    raw = source.model('cusp')
    tau, u = source.tau, source.u
    theta = 1 - 1/tau
    change = {source.h: tau**2*H}
    if branch == 'line':
        change[source.v] = H**2 - 2*u*H + theta*H
        parameters = (tau, H, u)
    elif branch == 'two_lines':
        change.update({u: H + 3, source.v: -H**2 - 6*H + theta*H})
        parameters = (tau, H)
    elif branch in ('conic', 'conic_line'):
        change.update({u: sp.Integer(3), source.v: theta*H})
        parameters = (tau, H)
        if branch == 'conic_line':
            change[source.h] = 6*tau**2
            change[source.v] = 6*theta
            parameters = (tau,)
    else:
        raise ValueError(branch)
    inputs = [sp.factor(f.subs(change, simultaneous=True)) for f in raw['inputs']]
    return dict(raw, inputs=inputs, parameters=parameters, branch=branch)


def quartic_operator(data):
    source_variables = data['source_variables']
    ring = sp.QQ.poly_ring(*data['parameters'])
    denominator = sp.lcm([sp.denom(c) for f in data['inputs']
                        for c in sp.Poly(f, *source_variables).coeffs()])
    assert source.unit_on_chart(denominator, 'cusp')
    # Multiplication of all five sections by one unit preserves homogeneous
    # annihilating equations, so this is the original operator over the base.
    inputs = [sp.Poly(sp.expand(f*denominator), *source_variables, domain=ring)
              for f in data['inputs']]
    powers = list(combinations_with_replacement(range(5), 4))
    polynomials = []
    monomials = set()
    for power in powers:
        product = sp.Poly(1, *source_variables, domain=ring)
        for index in power:
            product *= inputs[index]
        polynomials.append(product.as_dict())
        monomials.update(product.monoms())
    monomials = sorted(monomials)
    operator = sp.Matrix([[f.get(mon, 0) for f in polynomials] for mon in monomials])
    return operator, powers, denominator


def expected_free_coordinates(branch):
    t = source.tau
    if branch == 'line':
        return [20,39,40,41,45,46,58], [2*t**4,t**5,4*t**6,t**3,t**3,t**4,t**3]
    if branch in ('two_lines', 'conic'):
        return [19,20,39,40,41,45,46,47,58], [t**3,2*t**5,t**7,2*t**8,t**5,t**5,t**6,t**3,t**5]
    return [20,27,39,40,41,45,46,47,48,49,58], [12*t**3,6,48*t**6,24*t**7,t**4,6*t**4,3*t**5,t**2,24*t**6,2*t**3,6*t**4]


def verify(branch):
    data = stratum_data(branch)
    operator, powers, denominator = quartic_operator(data)
    assert operator.shape == (97,70)
    frame, certificate = prescribed_kernel(operator, data['parameters'], PIVOT_PAIRS[branch])
    free, values = expected_free_coordinates(branch)
    assert certificate['free_columns'] == free
    assert len(values) == frame.rows
    assert frame[:,free] == sp.diag(*values)
    assert all(source.unit_on_chart(x, 'cusp') for x in values)
    # prescribed_kernel checked the product with ALL original rows.
    ring = sp.QQ.poly_ring(*data['parameters'])
    assert (operator.to_DM().convert_to(ring)*frame.T.to_DM().convert_to(ring)).is_zero_matrix
    minor = sp.factor(sp.prod(values))
    expected = {'line':8*source.tau**28,
                'two_lines':4*source.tau**47,
                'conic':4*source.tau**47,
                'conic_line':429981696*source.tau**44}[branch]
    assert sp.expand(minor - expected) == 0
    return dict(branch=branch, original_operator_shape=list(operator.shape),
                input_denominator=str(denominator),
                generic_rank=certificate['rank'],
                uniform_quartic_dimension_lower_bound=frame.rows,
                distinguished_coefficient_columns=free,
                distinguished_monomials=[str(sp.prod(data['variables'][i] for i in powers[j])) for j in free],
                coefficient_minor=str(minor),
                kernel_identity_checked_over_original_parameter_ring=True,
                frame_independent_at_every_allowed_parameter=True,
                uniform_exact_kernel_dimension_claimed=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--branch', choices=(*BRANCHES,'all'), default='all')
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    results = []
    for branch in BRANCHES if args.branch == 'all' else (args.branch,):
        result = verify(branch)
        results.append(result)
        print('PASS:', branch, 'original quartics >=', result['uniform_quartic_dimension_lower_bound'],
              'at every parameter; unit coefficient minor', result['coefficient_minor'], flush=True)
    record = dict(date='2026-12-03',version=1,status='PASS',
                  arithmetic='exact polynomial identities and unit minors; no numerical specialization',
                  scope='cuspidal finite h + simple infinity, r=g12=1, tau*(tau-1)!=0',
                  results=results,
                  proof_dependencies=['finite-window marked conic bound six',
                      'quartic dimension bounded by the exceptional marked support',
                      'full cusp low-degree support stratification',
                      'no annihilating quartic of centre-coordinate degree at most one'],
                  full_AS_classification_claimed=False)
    if args.json:
        args.json.write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n')


if __name__ == '__main__':
    main()
