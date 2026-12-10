"""Exhaust all quadratic weight coincidences on the HM equality cone.

Use A=d-s>=0, B=g-d>=0, C=d+s-g>=0.  Every difference
has coefficients of one sign, so faces, not numerical samples, decide zeros.
"""
import json
from itertools import product

import sympy as sp


def verify():
    A, B, C = sp.symbols('A B C')
    d, s, g = A+B+C, B+C, A+2*B+C
    weights = [0, d, d+s, d+s+g]
    relations = [d, d+s, 2*d+s, d+s+g, 2*d+s+g, 2*d+2*s+g]
    strict, split = [], []
    for r in relations:
        first, second = [], []
        for j, k in product(range(4), repeat=2):
            f = sp.expand(weights[j]+weights[k]-r)
            coefficients = [f.coeff(v) for v in (A, B, C)]
            assert not (any(x > 0 for x in coefficients)
                        and any(x < 0 for x in coefficients))
            if coefficients[1] == 0:  # B>0; A,C may vanish.
                first.append([f'{j}{k}', str(f)])
            if coefficients[0] == coefficients[2] == 0:  # B=0; A,C>0.
                second.append(f'{j}{k}')
        strict.append(first)
        split.append(second)
    assert strict == [[['01', '0'], ['10', '0']],
                      [['02', '0'], ['11', 'A'], ['20', '0']],
                      [['12', '0'], ['21', '0']],
                      [['03', '0'], ['22', 'C'], ['30', '0']],
                      [['13', '0'], ['31', '0']],
                      [['23', '0'], ['32', '0']]]
    assert split == [['01', '10'], ['02', '20'],
                     ['03', '12', '21', '30'], ['03', '12', '21', '30'],
                     ['13', '31'], ['23', '32']]
    h = (0, 3, 5, 9)
    assert 2*h[1]-h[0]-h[2] == 2*h[2]-h[0]-h[3] == 1
    return {'cone': 'A,C>=0, B>0 for strict case; A,C>0,B=0 for split case',
            'strict_relation_supports_and_zero_conditions': strict,
            'split_relation_supports': split, 'secondary_weights': h,
            'limits': 'This checks all16 words at each of six relation weights. '
                      'PBW contraction, closed orbit and component membership '
                      'are proved separately in the manuscript.'}


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
