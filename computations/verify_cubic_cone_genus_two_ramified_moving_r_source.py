#!/usr/bin/env python3
"""All moving-r nodal source fibres: mu<=2 for m!=0; D3 in a plane for all J.

2026-12-03 / v1.  Rebuilds exact original relation columns.  The apparent
linear-rank exception lambda^2+r^3=0 is removed by a quadratic relation
whose minor is a basic parameter unit, with no further J-localization.
The rho=0 branch is included; no two-generator claim is made at m=0.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_moving_r_relations import (
    relations, simplified_moving_r_linear,
)


def verify(linear=None, quadratic=None):
    linear = linear or relations(1)
    quadratic = quadratic or relations(2)
    data = linear['data']
    r, lam, J = linear['parameters']
    a, b, c, d, e = data['variables']
    m, n = 2*J+1, data['tau']
    L, N = linear['matrix'], quadratic['matrix']
    simplified, variables = simplified_moving_r_linear(linear)
    A, _, _, _, E = variables

    # The first two simplified columns force cE=dE=0 at rank <=1.
    assert s.factor(simplified.extract((0, 2), (0, 1)).det()-(n-r)*d*E) == 0
    assert s.factor(simplified.extract((2, 3), (0, 1)).det()-(n-r)*c*E) == 0
    # On E=0 and (c,d)!=0, R3 forces b=0 and then d=0.  The first
    # component of R4 forces c=0 independently of m, rho, and r^3+lambda.
    assert simplified[1, 2] == -lam**2*r**2*b
    assert simplified[2, 2] == r**3*(lam-1)*d
    assert s.factor(simplified[0, 3].subs({b: 0, d: 0})-lam*r**3*(lam+1)*c) == 0

    # A separate direct chain of original minors proves b=d=c=0 on m!=0.
    assert s.factor(L.extract((0, 1), (2, 3)).det()+m*lam**4*r**2*b**2) == 0
    assert s.factor(L.extract((0, 2), (1, 2)).det().subs(b, 0)-r**3*d**2) == 0
    assert s.factor(L.extract((0, 2), (0, 1)).det().subs({b: 0, d: 0})
                    +lam*r**4*(lam+1)*c**2) == 0
    assert s.factor(L[1, 0]-lam**3*r**2*(a*r+lam*e)) == 0
    assert L[1, 3] == 0
    assert s.factor(L[2, 3].subs(b, 0)-r*(a*r-e)) == 0
    assert s.factor(L[3, 3]+a*r-lam**2*e) == 0
    # The last two entries of L[:,3] cannot both vanish at a projective
    # point of the a,e line, since lambda^2!=1.  Thus ar+lambda e=0.
    candidate = {a: -lam/r, b: 0, c: 0, d: 0, e: 1}
    shifted_candidate = {A: -lam/r, b: 0, c: 0, d: 0, E: 1}
    last = s.factor(simplified.extract((2, 3), (1, 3)).det().subs(shifted_candidate))
    assert s.factor(last+r*(lam-1)**2*(lam+1)**2*(lam**2+r**3)) == 0

    # This original quadratic relation removes the candidate even before
    # specializing to lambda^2+r^3=0.  Its second entry is especially small.
    assert s.factor(N[1, 0]+a**2*lam**3*r**3*(lam+1)) == 0
    witness = s.factor(L[:, 3].row_join(N[:, 0]).extract((1, 2), (0, 1)).det().subs(candidate))
    assert s.factor(witness+lam**5*r**2*(lam+1)**2) == 0
    assert not witness.has(J)
    # The apparent rank-one exception and rho=0 do not meet the allowed
    # chart: substitution r^3=-lambda leaves lambda*(lambda-1)!=0.
    assert s.expand(s.rem(lam**2+r**3, r**3+lam, r)-lam*(lam-1)) == 0

    return {
        'date': '2026-12-03', 'version': 1,
        'domain': 'r!=0, lambda!=0,+/-1, tau=r/lambda^2; all finite J',
        'source_rank_at_most_one_locus_for_all_J': 'contained in c=d=0',
        'source_fibre_dimension_bound_on_m_nonzero': 2,
        'rho_zero_included_in_m_nonzero_bound': True,
        'successive_original_rank_one_minors': [
            '-m*lambda^4*r^2*b^2', 'r^3*d^2 after b=0',
            '-lambda*r^4*(lambda+1)*c^2 after b=d=0'],
        'linear_rank_one_candidate': {
            'coordinates': ['-lambda/r', '0', '0', '0', '1'],
            'parameter_equation': 'lambda^2+r^3=0',
            'last_simplified_minor': str(last),
        },
        'quadratic_witness': {
            'linear_column': 3, 'quadratic_column': 0, 'rows': [1, 2],
            'quadratic_second_entry': '-a^2*lambda^3*r^3*(lambda+1)',
            'minor_at_candidate': str(witness), 'all_J_identity': 'PASS',
        },
        'relation_frames': [
            {'degree': degree, 'rank': relation['certificate']['rank'],
             'columns': relation['matrix'].cols,
             'rank_minor': str(s.factor(relation['certificate']['determinant'])),
             'operator_denominator': str(s.factor(relation['denominator'])),
             'all_original_identities_and_parameter_units': 'PASS'}
            for degree, relation in [(1, linear), (2, quadratic)]
        ],
        'scope_limit': 'No global mu<=2 claim at m=0. No noncyclic cover, realizability or AS assertion is inferred from the source bound alone.',
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    arguments = parser.parse_args()
    result = verify()
    if arguments.json:
        arguments.json.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    print('PASS: moving-r nodal source mu<=2 for m!=0, and D3 in c=d=0 for every J.')


if __name__ == '__main__':
    main()
