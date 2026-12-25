"""The A3 roots, collision monodromy, and the torus law for independent marks."""
from itertools import permutations
from fractions import Fraction

INDICES = tuple(range(4))


def root(i, j):
    return tuple(int(i == k)-int(j == k) for k in INDICES)


ROOTS = {root(i, j) for i, j in permutations(INDICES, 2)}


def difference(a, b):
    return tuple(x-y for x, y in zip(a, b))


def admissible():
    return {(a, b, c) for a, b, c in permutations(ROOTS, 3)
            if all(difference(x, y) in ROOTS for x, y in [(a, b), (a, c), (b, c)])}


def signed_permutations():
    return {tuple(root(p[i], p[3]) if sign > 0 else root(p[3], p[i])
                  for i in range(3))
            for p in permutations(INDICES) for sign in [-1, 1]}


def project(a):
    return tuple(Fraction(x, a[-1]) for x in a)


def evaluate(ordered, a):
    return tuple(Fraction(a[v.index(1)], a[v.index(-1)]) for v in ordered)+(Fraction(1),)


def ratio(a, b):
    return tuple(Fraction(x, y) for x, y in zip(a, b))


if __name__ == '__main__':
    print('ordered root bases:', len(admissible()))
    print('exactly the signed permutations:', admissible() == signed_permutations())
