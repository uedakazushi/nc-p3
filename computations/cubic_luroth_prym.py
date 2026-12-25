"""Lie algebra of the Prym via reduction of integral nilpotents mod 2."""
from itertools import combinations, product
from functools import cache
from flint import nmod_mat


def zero(n):
    return nmod_mat(2*n, 2*n, 2)


def insert(a, i, j, block):
    for r, s in product(range(2), repeat=2):
        a[2*i+r, 2*j+s] = block[r, s]


def basis2():
    for a, b, c, d in product(range(2), repeat=4):
        if (a*d-b*c) % 2:
            yield nmod_mat([[a, b], [c, d]], 2)


def transvections():
    return [nmod_mat([[x*y, x*x], [y*y, y*x]], 2) for x, y in [(1, 0), (0, 1), (1, 1)]]


def paired(n, i, j, a, b):
    t = zero(n)
    insert(t, i, i, a)
    insert(t, j, j, b)
    return t


def generate(n):
    unit = nmod_mat([[1, 0], [0, 1]], 2)
    t = transvections()
    for i, j in combinations(range(n), 2):
        for g in basis2():
            a = paired(n, i, j, unit, unit)
            insert(a, i, j, g)
            insert(a, j, i, g.inv())
            yield a
        for p, q in product(t, repeat=2):
            yield paired(n, i, j, p, q)


def brackets(n):
    a, b, _ = transvections()
    for i in range(n):
        u = paired(n, i, (i+1) % n, a, b)
        v = paired(n, i, (i+2) % n, b, a)
        yield u*v-v*u


@cache
def dimensions(n=8):
    initial = [a.entries() for a in generate(n)]
    derived = [b.entries() for b in brackets(n)]
    return len(initial), nmod_mat(initial, 2).rank(), nmod_mat(initial+derived, 2).rank()


if __name__ == '__main__':
    for n in (3, 4, 8):
        print(n, dimensions(n))
