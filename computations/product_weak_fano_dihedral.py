"""Isomorphism classes of the 16 resolutions of the four cubic determinants."""

from itertools import product

ORIENTATIONS = tuple(product((0, 1), repeat=4))


def resolution_orbits(period, reflection=None):
    """Act on directed edges by translations and optionally one reflection.

    A change of cyclic order reverses each arrow's sign as well as permuting
    edges. The reflection parameter denotes the index of the image of edge 0.
    """
    if period not in (1, 2, 4) or reflection not in (None, 0, 1, 2, 3):
        raise ValueError("Invalid period or edge index")
    orbits = set()
    for word in ORIENTATIONS:
        orbit = set()
        for shift in range(0, 4, period):
            orbit.add(word[shift:] + word[:shift])
            if reflection is not None:
                orbit.add(tuple(1 - word[(reflection + shift - i) % 4] for i in range(4)))
        orbits.add(frozenset(orbit))
    return sorted(orbits, key=min)


if __name__ == "__main__":
    for period in (1, 2, 4):
        print(period, [len(resolution_orbits(period, r)) for r in (None, 0, 1)])
