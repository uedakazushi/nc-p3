"""Exclude a divisor of extendible balanced edges by two compressed pencil minors."""
from itertools import combinations, combinations_with_replacement, permutations
from random import Random

from flint import nmod_mat

P = 1009
D = 219
FOUR = range(4)
FIVE = list(combinations_with_replacement(FOUR, 5))
SIX = list(combinations_with_replacement(FOUR, 6))


def jet_matrix(edge):
    # Four copies of S_5, with all linear multiples of maximal minors
    # in each copy, followed by gradients of sextics.
    rows = {m: j for j, m in enumerate(FIVE)}
    data = [[0] * 324 for _ in range(224)]
    for j, m in enumerate(SIX):
        for i in set(m):
            a = list(m)
            a.remove(i)
            data[56*i + rows[tuple(a)]][240+j] = m.count(i)
    for h, subset in enumerate(combinations(edge, 4)):
        poly = {}
        for perm in permutations(FOUR):
            sign = (-1)**sum(a > b for j,a in enumerate(perm) for b in perm[j+1:])
            terms = {(): sign}
            for r, y in zip(subset, perm):
                more = {}
                for x in FOUR:
                    if r[x][y]:
                        for m, c in terms.items():
                            key = tuple(sorted(m+(x,)))
                            more[key] = more.get(key, 0) + c*r[x][y]
                terms = more
            for m,c in terms.items():
                poly[m] = poly.get(m, 0) + c
        for m,c in poly.items():
            for i in FOUR:
                row = rows[tuple(sorted(m+(i,)))]
                for k in FOUR:
                    data[56*k+row][60*k+4*h+i] += c % P
    return nmod_mat(data, P)


def main():
    assert __debug__
    rng = Random(2044)
    def block(sign):
        return [[rng.randrange(P) if (i//2)^(j//2) == sign else 0
                 for j in FOUR] for i in FOUR]
    base = [block(i) for i in (0,0,1,1,1)]
    a, b = block(0), block(0)
    assert nmod_mat([[x for row in r for x in row] for r in base+[a,b]], P).rank() == 7
    A = jet_matrix(base+[a])
    B = jet_matrix(base+[b])-jet_matrix(base+[block_zero()])
    assert A.rank() >= D and jet_matrix(base+[b]).rank() >= D
    def projection(m,n):
        return nmod_mat(m,n,[rng.randrange(P) for _ in range(m*n)],P)
    polynomials = []
    for _ in range(2):
        left, right = projection(D,224), projection(324,D)
        C = left*A*right
        assert C.det()
        # det(u*C - v*left*B*right) on v=1, divided by det C.
        polynomials.append(C.solve(left*B*right).charpoly())
    g = polynomials[0].gcd(polynomials[1])
    while not g[0]:
        g = g.right_shift(1)
    print('ranks at basis vectors', A.rank(),jet_matrix(base+[b]).rank(),
          'gcd degree',g.degree())
    assert g.degree()==0


def block_zero():
    return [[0]*4 for _ in FOUR]


if __name__ == '__main__':
    main()
