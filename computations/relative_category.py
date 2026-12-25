"""Truncation at 1 of a varying skew polynomial algebra over Q[t]/(t^order).

The Koszul cochains start at Q_i, before restricting to the truncation
of Q_0. Columns in the first map are multiplication by basis monomials.
Their independence and exactness at the next two terms are tested over Q.
"""
from itertools import combinations, combinations_with_replacement

from flint import fmpz_mat

VARIABLES = range(4)
# The ordered product x_b x_a, b > a, acquires (1+t)^weight(b,a).
WEIGHTS = ((), (1,), (-2, 3), (1, -1, 2))


def basis(i, k):
    """Pairs of k-element Koszul index and ordered monomial of degree k-i."""
    if i > k:
        return []
    return [(w, m) for w in combinations(VARIABLES, k)
            for m in combinations_with_replacement(VARIABLES, k - i)]


def differential(i, k, order):
    """Flatten the degree k differential into a matrix in the t-power basis."""
    if order < 1 or not 0 <= k < 4:
        raise ValueError("need positive order and a Koszul differential")
    source, target = basis(i, k), basis(i, k + 1)
    rows = {b: j * order for j, b in enumerate(target)}
    matrix = fmpz_mat(len(target) * order, len(source) * order)
    for j, (w, m) in enumerate(source):
        for a in VARIABLES:
            if a in w:
                continue
            row = rows[tuple(sorted(w + (a,))), tuple(sorted(m + (a,)))]
            # Cross larger letters of w in the exterior relation, and
            # larger letters of m in the opposite direction in the product.
            sign = (-1) ** sum(b > a for b in w)
            power = (sum(WEIGHTS[b][a] for b in m if b > a)
                     - sum(WEIGHTS[b][a] for b in w if b > a))
            factor = sign
            for h in range(order):
                for s in range(order - h):
                    matrix[row + h + s, j * order + s] = factor
                factor = factor * (power - h) // (h + 1)
    return matrix


def check(i, order):
    product, d0, d1 = (differential(i, k, order) for k in range(3))
    assert (d0 * product).is_zero() and (d1 * d0).is_zero()
    hom = d0.ncols() - d0.rank()
    ext = d1.ncols() - d1.rank() - d0.rank()
    assert product.rank() == product.ncols() == hom
    assert ext == 0
    return hom, ext


if __name__ == "__main__":
    for source_order in (1, 2, 3):
        print("order", source_order,
              [check(i, source_order) for i in (-1, 0, 1)])
