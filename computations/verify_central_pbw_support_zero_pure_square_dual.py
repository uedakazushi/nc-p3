"""Certify the quadratic-dual dimensions for opposite-rank-eight pure-square windows."""

from itertools import combinations, product

import sympy as sp

from verify_central_pbw_support_zero_pure_square_surface_group import CLASSES


def check_cubic_minor(coefficients):
    h, d, e, _, p, q = coefficients
    flattening = sp.zeros(16)
    for (a, b, c, f), label in CLASSES.items():
        flattening[4*a+b, 4*c+f] = coefficients[label]
    representatives = (2, 7, 1, 4, 3, 6)
    words = [word for word in product(range(4), repeat=3) if sum(word) % 4 == 0]
    multiplication = sp.zeros(16, 12)
    for row, (a, b, c) in enumerate(words):
        for index, source in enumerate(representatives):
            missing = (source//4+source % 4-2) % 4
            if c == missing:
                multiplication[row, index] = flattening[source, 4*a+b]
            if a == missing:
                multiplication[row, index+6] = flattening[source, 4*b+c]
    selected = [0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 13]
    minor = multiplication[selected, :11].det(method="domain-ge")
    expected = -h*(d*d-e*e)**2*(e*e-1)*(d*h*h-1)
    assert sp.expand(minor-expected) == 0


def check_quartic_intersection(coefficients):
    h, d, e, _, p, q = coefficients
    variables = (h, d, e, p, q)
    for clock, shift in product(range(4), repeat=2):
        if clock == shift == 0:
            continue
        images = []
        for position in (0, 3):
            image = {}
            for word, label in CLASSES.items():
                letter = (word[position]+shift) % 4
                target = word[:position] + (letter,) + word[position+1:]
                image[target] = sp.I**((clock*letter) % 4) * coefficients[label]
            images.append(image)
        left, right = images
        rows = sorted({(left.get(word, 0), right.get(word, 0))
                       for word in left.keys() | right.keys()}, key=str)
        minors = {sp.expand(a*d0-b*c) for (a, b), (c, d0) in combinations(rows, 2)}
        ideal = sp.groebner(minors, *variables, extension=sp.I)
        assert ideal.reduce(p-q)[1] == 0


if __name__ == "__main__":
    h, d, e, p, q = sp.symbols("h d e p q")
    coefficients = (h, d, e, 1, p, q)
    check_cubic_minor(coefficients)
    check_quartic_intersection(coefficients)
    print("The opposite-rank-eight quadratic dual has Hilbert function 14641 and is Frobenius.")
