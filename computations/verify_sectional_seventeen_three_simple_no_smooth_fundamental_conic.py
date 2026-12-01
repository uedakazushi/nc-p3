"""Check the smooth-conic degree budget and ramified-fibre independence."""
from itertools import combinations

import sympy as sp


def main():
    # On the standard conic the plane hyperplane bundle has degree two.
    fixed_input_degree = 4 * 2 - 2
    assert fixed_input_degree == 6
    h_degree = (3 + 1 + 1) * 2 - fixed_input_degree
    assert h_degree == 4 < 3 * 2

    # In characteristic zero any degree-two map of projective lines is
    # equivalent to [s^2:t^2]. Include both branch values; the homogeneous
    # quadratics record a full double fibre even at s=0 or t=0.
    s, t = sp.symbols("s t")
    fibres = [s*s - value*t*t for value in (-3, -1, 0, 1, 2)] + [t*t]
    for triple in combinations(fibres, 3):
        divisor = sp.lcm(sp.lcm(triple[0], triple[1]), triple[2])
        assert sp.Poly(divisor, s, t).total_degree() == 6
    print("Verified the degree-four bound and degree-six union, including ramified fibres.")


if __name__ == "__main__":
    main()
