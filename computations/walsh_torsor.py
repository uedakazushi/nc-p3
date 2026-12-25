"""Class arithmetic of the two genus-one fibrations on the single-axis locus."""

import sympy as sp


def incidence_intersection(x, y):
    """(xH+yL)^4 on the incidence in P^3 x P^3 of class 8H²+4HL+L²."""
    return 4*x**3*y + 24*x**2*y**2 + 32*x*y**3


def normalized_direct_image(degree, twist, orientation=1):
    """Euler characteristic from a normalized Poincare class and two axes."""
    return degree*twist-orientation**2


def torsors():
    for order in (4, 8):
        base = 4 % order
        switched = (1+base) % order
        yield (order, base, switched, 3 % order, 9 % order)


def intertwiner_rank_pairs(n):
    """Kernel and image dimension inequalities for two irreducible determinants."""
    for rank in range(n+1):
        if rank in (0, n):
            yield rank, rank
        else:
            for other in range(n+1):
                if other > rank and n-other > n-rank:
                    yield rank, other


def degree_shift():
    d, e = sp.symbols('d e')
    difference = normalized_direct_image(4, e) - normalized_direct_image(4, d)
    return sp.solve(difference-4, e)[0]-d


if __name__ == '__main__':
    print('Intertwiner ranks:', list(intertwiner_rank_pairs(4)))
    print('Difference of degrees:', degree_shift())
    print('Torsors:', list(torsors()))
