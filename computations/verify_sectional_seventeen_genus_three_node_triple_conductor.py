"""Check nodal mark budgets and the intersection rules for two four-centre lines."""

from itertools import combinations, product

import sympy as sp


def check_budget():
    for s, t, n in product(range(4), range(3), range(4)):
        if n <= s and 14-t-n <= 11:
            assert n+1+t >= 4


def check_lines():
    # Two external balanced mixed pairs, the proper star, and three pure old labels.
    labels = set(range(8))
    mixed = [{0,1}, {2,3}]
    old = {5,6,7}
    lines = [set(c) for c in combinations(labels, 4)]
    for first, second in combinations(lines, 2):
        if len(first & second) != 1:
            continue
        if any(0 < len(pair & line) < 2 for pair in mixed for line in (first, second)):
            continue
        assert old & (first | second)


def normal_determinant():
    a, b, c, beta, gamma, eps = sp.symbols('a b c beta gamma eps')
    matrix = sp.Matrix([[a,b,0,0], [b,c,0,0], [0,0,0,eps*beta],
                        [0,0,eps*beta,eps*gamma]])
    assert sp.expand(matrix.det() + eps**2*(a*c-b**2)*beta**2) == 0


if __name__ == '__main__':
    check_budget()
    check_lines()
    normal_determinant()
    print('PASS: nodal length-two mark budget, two-line obstruction, normal Schur determinant')
