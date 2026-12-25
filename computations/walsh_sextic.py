"""Two determinantal sextic pencils on an isotropic quartic."""

from itertools import product
import sympy as sp

# Basis: hyperplane, first elliptic pencil, first sextic.
GRAM = sp.Matrix([[4, 8, 6], [8, 0, 4], [6, 4, 4]])
H, C, A = sp.eye(3).columnspace()
F = 4*H-C
OTHER = H+C-A


def inner(u, v):
    return (u.T*GRAM*v)[0]


def squares():
    return [inner(a, a) for a in (A, OTHER, A-OTHER, A-H, A-2*H)]


def pencils(elliptic):
    return [a for a in [A, OTHER, 3*H-A, 3*H-OTHER]
            if inner(elliptic, a) == 4]


def periods(index=8, picard_degree=4):
    """Divisibility bounds from the torsors and both projections of a bundle."""
    for a in sp.divisors(index):
        if a*a % index:
            continue
        allowed = {m for m, d in product(range(1, 5), range(a))
                   if (m-picard_degree*d) % a == 0}
        yield a, sorted(allowed)


if __name__ == '__main__':
    print('Determinant and squares:', GRAM.det(), squares())
    print('Sextic intersection:', inner(A, OTHER))
    print('Torsor periods and obstruction bounds:', list(periods()))
