"""Enumerate line supports in the two external doublets of the nonordinary nodal case."""

from itertools import combinations


def verify():
    external = (frozenset((0,1)), frozenset((2,3)))
    star = 4
    root = {5,6,7}
    admissible = []
    for points in combinations(range(8), 3):
        support = set(points)
        if support & root:
            continue
        if any(0 < len(support & chain) < len(chain) for chain in external):
            continue
        admissible.append(support)
    assert admissible == [set(chain)|{star} for chain in external]
    contact = [(a,b,1) for a in range(2,6) for b in range(2,6) if a+b+1+3 <= 8]
    assert contact == [(2,2,1)]
    for line in admissible:
        assert 4-len(line) == 1
        assert 3-len(line & {0,2}) == 2
    assert 4-len(set.union(*admissible)) < 0
    print('PASS: nonordinary third-sheet supports, input and kernel degrees')


if __name__ == '__main__':
    verify()
