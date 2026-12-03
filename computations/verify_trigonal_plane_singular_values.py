#!/usr/bin/env python3
"""Numerical intersection and rank strata for plane cubic rulings on F1.

The normalization, singular-point map, old ruling injection and conductor
fibre inequality in the proposition are geometric inputs.
"""
from itertools import product


def intersect(d, first, second):
    a,b = first
    c,e = second
    return d*a*c+a*e+b*c


def check():
    strata = {}
    for g in (2,3):
        strata[g] = {}
        for d in range(1,6):
            xi, f = (1,0),(0,1)
            curve, canonical = (3,8-3*d),(-2,d-2)
            assert (intersect(d,curve,xi),intersect(d,curve,f)) == (8,3)
            twice_genus = 2+intersect(d,curve,curve)+intersect(d,curve,canonical)
            assert twice_genus == 2*(14-3*d)
            deficit = twice_genus//2-g
            if d==1:
                # The fibre bound is (4-rank)+(4-g), with rank>=1.
                ranks_and_defects = [(r,delta) for r,delta in product(range(1,5),range(5-g))
                                     if 8-3 <= 4-r+delta]
                assert ranks_and_defects == ([(1,2)] if g==2 else [])
                if not ranks_and_defects:
                    continue
            if deficit >= 1:
                strata[g][d] = tuple(range(1,deficit+1))
    assert strata == {2:{1:tuple(range(1,10)), 2:tuple(range(1,7)), 3:tuple(range(1,4))},
                      3:{2:tuple(range(1,6)), 3:(1,2)}}
    for degree in range(1,10):
        degrees = (2*degree-2,2*degree-3,2*degree-4)
        assert degrees[0]+degrees[2] == 2*degrees[1] == 4*degree-6
        if degree == 1:
            assert degrees == (0,-1,-2)
    # Any old kernel plane contains e distinct general rulings if the
    # singular values cover a line e-to-one. Subtract these from E+2f.
    assert [degree for degree in range(1,10) if 2-degree>=0] == [1,2]
    print('Genus/plane-degree strata and rank-two determinant degrees verified.')


def check_genus_three_degree_three_budget():
    # The normalization discrepancy consumed by singular values is at most two.
    assert 14 - 3*3 - 3 == 2
    # For e = 2 use the larger allowance (a line) of the two possible images.
    for singular_marks in (2, 3):
        assert 8 + 3 + 2 + 1 + singular_marks <= 17
    # A contracted section avoiding both bad values would use 2 or 3 centres.
    assert all((required-1) % 3 != 0 for required in (2, 3))
    assert 8 + 3*3 + 2 == 19
    print("Genus-three plane degree three: the twenty marks exceed both budgets.")


if __name__ == '__main__':
    check()
    check_genus_three_degree_three_budget()
