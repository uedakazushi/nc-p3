"""Check the mark budget, mixed-chain alternatives, and transverse discriminant."""

from itertools import combinations, product

import sympy as sp


def mark_budget():
    survivors = []
    for s, t, finite in product(range(3), range(3), range(3)):
        if finite > s or 14-s-t+finite > 11:
            continue
        on_conductor = 1+s-finite  # the unmarked vertex also needs a curve
        assert t >= 1 and on_conductor+t >= 4
        if on_conductor+t <= 4:
            survivors.append((s, t, finite))
    assert survivors == [(1, 2, 0), (2, 1, 0), (2, 2, 1)]


def crossing_lines():
    centres = set(range(8))
    four_lines = [set(row) for row in combinations(centres, 4)]
    for size in range(3, 9):
        star = set(range(size))
        for first, second in product(four_lines, repeat=2):
            if not star <= first or star & second or len(first & second) != 1:
                continue
            assert size == 3
            # Outside the star are a root-free mixed pair and three root marks.
            for root in combinations(centres-star, 3):
                assert len(second.intersection(root)) >= 2


def transverse_discriminant():
    u, c, h, i, j = sp.symbols('u c h i j')
    form = c*h*u - (i*u+j)**2
    assert sp.expand(sp.discriminant(form, u) - c*h*(c*h-4*i*j)) == 0


if __name__ == '__main__':
    mark_budget()
    crossing_lines()
    transverse_discriminant()
    print('PASS: four distinct contraction values, four-centre line obstruction, cusp discriminant')
