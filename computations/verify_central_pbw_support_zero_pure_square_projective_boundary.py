"""Check ranks and the two orbits of projective pure-square nodes."""

import sympy as sp

from verify_central_pbw_support_zero_pure_square_surface_fixed import GENERATORS, I
from verify_central_pbw_support_zero_pure_square_surface_group import CLASSES


def canonical(point):
    first = sp.sympify(next(entry for entry in point if entry != 0))
    return tuple(sp.expand(entry/first) for entry in point)


def orbit(seed):
    points = {canonical(seed)}
    queue = list(points)
    for point in queue:
        for generator in GENERATORS.values():
            image = canonical(generator * sp.Matrix(point))
            if image not in points:
                points.add(image)
                queue.append(image)
    return points


def adjacent_rank(point):
    adjacent = sp.zeros(16)
    for (a, b, c, d), label in CLASSES.items():
        adjacent[4*a+b, 4*c+d] = point[label]
    return adjacent.rank()


def check():
    finite = {(h, h*h, h*h*p, 1, p, p) for h in (1, I, -1, -I) for p in (1, -1)}
    infinity = {(0, 0, 0, 0, 1, 0), (0, 0, 0, 0, 0, 1),
                (0, 0, 1, 0, 1, -1), (0, 0, 1, 0, -1, 1)}
    polynomial = {(0, d, 0, r, p, -p) for d, r in ((0, 1), (1, 0)) for p in (I, -I)}
    singular = finite | infinity | polynomial
    h, d, e, r, p, q = values = sp.symbols("h d e r p q")
    equations = sp.Matrix([h*h-d*r, e*(p+q)-2*d*r, p*q+e*e-r*r-d*d])
    jacobian = equations.jacobian(values)
    for point in singular:
        assert jacobian.subs(dict(zip(values, point))).rank() == 2
        assert adjacent_rank(point) == (6 if point in polynomial else 4)
    assert orbit(next(iter(finite))) == {canonical(point) for point in finite | infinity}
    assert orbit(next(iter(polynomial))) == {canonical(point) for point in polynomial}

    image = GENERATORS["F"] * sp.Matrix([0, 0, e, 1, p, -p])*4
    assert image[0] == -2*e and sp.expand(image[3]+2*(I+p)) == 0
    assert sp.expand((image[4]+image[5])/2-2*e) == 0
    assert sp.expand(image[4]-image[5]) == -8


if __name__ == "__main__":
    check()
    print("Sixteen projective nodes: one twelve-point rank-four orbit and one four-point polynomial orbit.")
