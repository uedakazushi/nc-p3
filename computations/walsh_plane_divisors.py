"""Exceptional norm divisors on the exchanged Walsh quartic."""

from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from walsh_plane_bitangents import exceptional, residue, square
from walsh_plane_walls import discriminants, norm_squares

# Representatives of twice a dual vector of D4, modulo twice D4.
D4 = {0: (0, 0, 0, 0), 3: (2, 0, 0, 0), 5: (1, 1, 1, 1), 6: (-1, 1, 1, 1)}


def split_form(z):
    """Convert a binary plane residue to six A1 bits and the D4 component."""
    left, tail = (z >> 1) & 15, z >> 5
    if left.bit_count() % 2:
        left ^= 15
    odd = tail.bit_count() % 2
    return ((z & 1) | (left << 1) | (odd << 5), tail ^ (7*odd))


def negative_square(z):
    a, d = split_form(z)
    return -2*a.bit_count() - sum(c*c for c in D4[d])


def normal(t, z):
    """Return U coefficients and square in the negative summand."""
    nn = negative_square(z)
    q, r = divmod(-2*(4*t-1) - nn, 8)
    if r or t < 1:
        raise ValueError((t, z))
    return 2, 2*q, nn


def multiples(t):
    return [(m, ((4*t-1)//(m*m) + 1)//4) for m in range(1, isqrt(4*t-1)+1, 2)
            if (4*t-1) % (m*m) == 0]


def imprimitive_walls():
    return [(-xx//2, m, s) for xx in norm_squares() for m, s in multiples(-xx//2) if m > 1]


if __name__ == '__main__':
    print('form and exceptional classes:', len({split_form(z) for z in range(256)}),
          sum(negative_square(z) % 8 == 2 for z in range(256)))
    print('imprimitive walls:', imprimitive_walls())
    print('t=6:', discriminants(6), normal(6, residue(exceptional()[0])))
