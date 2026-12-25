"""Quadrics acting on the middle cohomology of a four-section bundle."""

from itertools import combinations_with_replacement, product

import sympy as sp

from verify_twenty_point_companion import gram_half, quotient_map


def dot(x, y, ruled):
    """Use the two rulings, or the negative section and one fiber."""
    return x[0]*y[1] + x[1]*y[0] - ruled*x[0]*y[0]


def residual_classes(ruled):
    """Find the fixed and moving classes before restriction to the exceptional curve."""
    if ruled not in (0, 2):
        raise ValueError('Expected a smooth quadric or a resolved cone')
    h = (1, 1+ruled//2)
    classes = list(product(range(3), range(2*h[1]+1)))
    for d0, d1 in product(classes, repeat=2):
        a = tuple(2*i-j-k for i, j, k in zip(h, d0, d1))
        if min(a) < 0 or a[1] < ruled*a[0]:
            continue
        if dot(h, d0, ruled) or dot(h, a, ruled) < 2:
            continue
        z = 10+dot(d0, d0, ruled)
        c = tuple(3*i-j for i, j in zip(h, d0))
        if z <= dot(c, d1, ruled)+dot(a, a, ruled):
            yield d0, d1, a


def commutative_piece(k, degree):
    """Compute the degree piece of the module presented by the ten columns of k."""
    monomials = list(combinations_with_replacement(range(4), degree))
    factors = list(combinations_with_replacement(range(4), degree-1))
    relations = sp.zeros(4*len(monomials), k.cols*len(factors))
    for j, v in enumerate(factors):
        for i in range(4):
            a = monomials.index(tuple(sorted(v+(i,))))
            relations[4*a:4*a+4, k.cols*j:k.cols*(j+1)] = k[4*i:4*i+4, :]
    return quotient_map(relations)


def multiplication(sign):
    """Recover the Rao module from a single edge and compute the ten operators."""
    k = sp.Matrix.hstack(*gram_half(sign).nullspace())
    pieces = [commutative_piece(k, d) for d in range(1, 4)]
    mats = [pieces[1][:, 4*i:4*i+4] for i in range(10)]
    return (4, *(a.rows for a in pieces)), mats


if __name__ == '__main__':
    for r in (0, 2):
        print('F', r, list(residual_classes(r)))
    for sign in (1, -1):
        dims, mats = multiplication(sign)
        print(sign, dims, sp.Matrix.vstack(*(a.reshape(1, 16) for a in mats)).rank())
