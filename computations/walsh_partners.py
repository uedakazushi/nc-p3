"""Fixed tangent dimensions on the smooth component of quartic maps to Q^4."""

from itertools import combinations_with_replacement, product
from math import comb


def monomials(p, d):
    """Signs on S^d for an involution with p positive coordinates in dimension 4."""
    return [(-1)**sum(i >= p for i in word)
            for word in combinations_with_replacement(range(4), d)]


def tangent(p, sign, k):
    """Invariant tangent via the actual counts on quartics and octics."""
    vector = [1]*k + [-1]*(6-k)
    quartics = sum(a*b == 1 for a, b in product(vector, monomials(p, 4)))
    octics = monomials(p, 8).count(sign)
    return quartics - 1 - octics


def count_rows():
    """Return rows after the geometric exclusions of the proof."""
    answer = []
    cases = [(3, 1, 5)] + [(2, 1, k) for k in range(6, 2, -1)] + [(2, -1, 3)]
    for p, sign, k in cases:
        u = tangent(p, sign, k)
        da = 2*p*(4-p)
        dg = k*(6-k) if sign == 1 else 2*comb(3, 2)
        answer.append((p, sign, k, u, da, dg, u+da+dg))
    return answer


def fixed_plane(first=4, second=8):
    """Riemann-Roch on the plane in four successive twists."""
    def polynomial(m):
        return ((m+2)*(m+1) + first*m - second
                + (first**2 + 3*first)//2)
    return [polynomial(-i) for i in range(4)]


if __name__ == '__main__':
    for row in count_rows():
        print(row)
    print('Euler characteristics on the fixed plane:', fixed_plane())
