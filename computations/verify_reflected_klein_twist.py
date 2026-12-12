"""Reflected repeated surface in the negative Klein component over QQ(i)(s,c)."""
from itertools import product

import sympy as sp

from verify_split_repeated_surface import S, C, surface


def verify():
    w = surface(S, C)
    assert len(w) == 28
    f = (S**2 - 1)/(2*S)
    d = (sp.I*f/(S*C), sp.I*f/(S*C), f/C, -f/C, sp.I/S, -sp.I/S, 1, 1)
    z = {q: sp.factor(v / sp.prod(d[2*j + x % 2] for j, x in enumerate(q) if x >= 2))
         for q, v in w.items()}
    u = {}
    for q, v in z.items():
        assert sum(q) % 2 == 0
        assert sp.cancel(z[tuple(x ^ 2 for x in q)] + v) == 0
        r = tuple(x ^ (2*(sum(q[:j]) % 2)) for j, x in enumerate(q))
        u[r] = sp.factor(v * sp.I**(r[0] - r[1]))
    assert len(u) == 28
    for (a, b, e, g), v in u.items():
        assert sp.cancel(u[e, b, a, g] - v) == sp.cancel(u[a, g, e, b] - v) == 0

    # Fourier transform on the high bit, followed by a constant translation
    # on both even positions to put the rank-two colors first.
    def hadamard(a, b):
        return int(a % 2 == b % 2)*(-1)**((a//2)*(b//2))

    words = list(product(range(4), repeat=4))
    def fourier(tensor, q):
        return sp.factor(sum(v*sp.prod(hadamard(x, y) for x, y in zip(p, q))
                             for p, v in tensor.items()))

    def phase(q):
        return (-1)**sum((x % 2)*(y//2) for j, y in enumerate(q) for x in q[:j])

    h = {}
    for q in words:
        a, b, e, g = q
        v = fourier(u, q)
        assert v == 0 or a ^ b ^ e ^ g == 2
        h[a ^ 1, b, e ^ 1, g] = v
        # Multiplication by i^(r0-r1) shifts both high Fourier bits and
        # adds two one-letter phases. Undo these before checking the twist.
        assert sp.cancel(v - sp.I**(a % 2 - b % 2) *
                         phase((a ^ 2, b ^ 2, e, g)) *
                         fourier(z, (a ^ 2, b ^ 2, e, g))) == 0

    ranks = []
    for k in range(4):
        m = sp.Matrix(4, 4, lambda i, j: h[i, i ^ k, j, j ^ k ^ 2])
        ranks.append(m.subs({S: 2, C: 3}).rank())
    assert ranks == [2, 1, 2, 1]
    print('PASS: both swaps, total 2, all 256 twist identities, ranks', ranks,
          'at (2,3); constant by connectedness and constant sum six.')


if __name__ == '__main__':
    verify()
