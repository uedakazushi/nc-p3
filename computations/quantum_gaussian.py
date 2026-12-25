"""The (1,2) Gaussian pencil and the twelve nodes above six singular values."""
from itertools import product
from functools import cache

import sympy as sp

I = sp.I
PI = 1+I
H = sp.Matrix([[2, -PI.conjugate()], [-PI, 2]])
PAIRS = [sp.Matrix(m) for m in [
    [[0, 1], [-PI, 1]], [[1, 0], [1, -PI.conjugate()]], [[-1, 1], [-I, 1]],
]]
E2 = (0, 1, I, 1+I)
POINTS = tuple(product(E2, repeat=2))
BASE = frozenset(product([0, 1+I], repeat=2))


def reduce(z):
    a, b = z.expand().as_real_imag()
    return int(a) % 2+(int(b) % 2)*I


def apply(m, point):
    return tuple(reduce(z) for z in m*sp.Matrix(point))


@cache
def incidence():
    result = []
    for m in PAIRS:
        for choice in [(0, 1+I), (1+I, 0)]:
            first, second = [{p for p in POINTS if apply(m, p)[j] == choice[j]}
                             for j in [0, 1]]
            result.append((first, second))
    return result


def nodes():
    return [u & v for u, v in incidence()]


if __name__ == '__main__':
    print('common Hermitian matrix:', all((m.H*m-H).expand().is_zero_matrix for m in PAIRS))
    print('six node pairs:', nodes())
    print('remaining two-torsion:', set(POINTS)-set.union(*nodes()))
