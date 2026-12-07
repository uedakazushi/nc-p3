"""Verify the parameter moves and matching support orbits for quantum attraction."""

from collections import Counter
from itertools import combinations

from sympy import I, Matrix, cancel, diag, eye, symbols


def check_parameter_moves():
    x, p = symbols("x p", nonzero=True)
    fourier = Matrix([
        [0, 0, -2, 0, 1, 1],
        [0, -2*I, 0, 2*I, -1, 1],
        [-4, 0, 2, 0, 1, 1],
        [0, 2*I, 0, -2*I, -1, 1],
        [4, -4, 2, -4, 1, 1],
        [4, 4, 2, 4, 1, 1],
    ])
    exchange = eye(6).permute_rows([0, 3, 2, 1, 5, 4])
    phase = diag(1, -1, 1, -1, 1, 1)
    axis = Matrix([0, 0, 0, 1, p, 1/p])
    assert phase * axis == -Matrix([0, 0, 0, 1, -p, -1/p])
    assert (exchange * fourier**2 * axis).applyfunc(cancel) == 16*Matrix(
        [0, 0, 0, 1, 1/p, p]
    )
    other = Matrix([x, x**2, x, 1, x+I*(x**2-1), x-I*(x**2-1)])
    image = (exchange * fourier * other).applyfunc(cancel)
    assert list(image[:3]) == [0, 0, 0]
    assert cancel(image[3] - 4*I*(1-x**2)) == 0
    assert cancel(image[4] + image[5] - 16*x) == 0
    assert cancel(image[4]*image[5] - image[3]**2) == 0


def check_support_orbits():
    cycle = (1, 3, 0, 2)
    letters = frozenset(range(4))
    partner = (3, 2, 1, 0)
    orbit_counts = Counter()
    unseen = {frozenset(subset) for size in (1, 2, 3) for subset in combinations(letters, size)}
    while unseen:
        support = next(iter(unseen))
        orbit = {support}
        for _ in range(3):
            support = frozenset(cycle[i] for i in support)
            orbit.add(support)
        unseen -= orbit
        orbit_counts[len(support), any(partner[i] in support for i in support)] += 1
    assert orbit_counts == {(1, False): 1, (2, False): 1, (2, True): 1, (3, True): 1}


if __name__ == "__main__":
    check_parameter_moves()
    check_support_orbits()
    print("Quantum parameter moves and the four nonempty support orbits verified.")
