"""Integral checks for the even-eight criterion on the rank-nine Walsh loci."""

from collections import Counter
from itertools import product


def product_mod2(x, y):
    return (x & y).bit_count() % 2


def form_twice(x):
    """Twice the discriminant square on the plane lattice modulo 4."""
    return (2*(x & 1) - x.bit_count()) % 4


def radical(d):
    # The plane vector d pairs with the additional Picard generator.
    return [x for x in range(256) if not product_mod2(x, d)]


def even_part(d):
    return [x for x in radical(d) if not x.bit_count() % 2]


def eight_form(x):
    """Use coordinate zero as the parity bit and fix coordinate seven to zero."""
    b = (x & 127) << 1
    return (b + b.bit_count() % 2) & 255


def split(z):
    # d = l - k has binary coordinates 11111110. k+d is the line.
    return (z & 1, z >> 1)


def target_form(x):
    line, rest = split(x)
    return (line - rest.bit_count()) % 4


def square_roots(a):
    return [u for u in range(a) if (u*u+1) % a == 0]


def even_eight(t):
    return t >= 2 and bool(square_roots(4*t-3))


def determinant_ratio(rank, dim):
    return 2**(rank-2*dim)


def quotient_types():
    """Enumerate images in small 2-primary gluings of index two.

    Pair a nonzero isotropic vector with the order-two element in a cyclic
    summand. Represent the discriminant of N by even subsets modulo complement.
    """
    # Bits 1,2,3 and their parity bit give an isotropic class of weight four.
    u = 7
    for h in (4, 8, 16, 32):
        pairs = [(x, y) for x, y in product(range(64), range(h))
                 if product_mod2(eight_form(u), eight_form(x)) == y % 2]
        def representative(x, y):
            return min((x, y), (x ^ u, (y+h//2) % h))
        quotient = {representative(x, y) for x, y in pairs}
        killed = [w for w in quotient if representative(0, 2*w[1] % h) == (0, 0)]
        yield h, len(quotient), len(killed)


if __name__ == '__main__':
    print('radical and even part:', len(radical(254)), len(even_part(254)))
    print('even squares:', sorted(Counter(form_twice(x) for x in even_part(254)).items()))
    print('even eights:', [t for t in range(2, 14) if even_eight(t)])
    print('gluing:', list(quotient_types()))
