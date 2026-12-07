"""Compute the two normal quotients and certify the elliptic point correspondence."""

from itertools import combinations, permutations
from math import gcd

import sympy as sp
from sympy.polys.domains import QQ_I

from verify_central_pbw_support_zero_pure_square_exception_koszul import (
    COEFFICIENTS, CUTS, INDEPENDENT, LETTERS, PRIME, ROOT, echelon, relation_matrix,
)
from verify_central_pbw_support_zero_pure_square_surface_group import CLASSES


def quadrics(h, p, q, divide):
    x = divide(p+q, 2)
    alpha = divide(2*x*q-1-h**4, h**4-1)
    first = [((1, 3), alpha), ((2, 2), h*(alpha+1)), ((3, 1), 1)]
    second = [(tuple((j+1) % 4 for j in word), value) for word, value in first]
    return [first, second]


def modular_relations():
    h, _, _, _, p, q = COEFFICIENTS
    normal = quadrics(h, p, q, lambda a, b: a*pow(b % PRIME, -1, PRIME) % PRIME)
    return [CUTS[source] for source in INDEPENDENT]+normal


def check_hilbert():
    relations = modular_relations()
    generators = [(sum(rel[0][0]) % 4, rel) for rel in relations]
    for count in (1, 2):
        shift_step = 2 if count == 1 else 1
        for degree in range(3, 7):
            step = max(shift_step, 4//gcd(degree, 4))
            seen = set()
            dimension = 0
            for weight in LETTERS:
                if weight in seen:
                    continue
                orbit = {(weight+j*degree) % 4 for j in range(0, 4, shift_step)}
                seen.update(orbit)
                for exponent in range(0, 4, step):
                    character = pow(ROOT, exponent, PRIME)
                    words, matrix = relation_matrix(degree, weight, step, character,
                                                    generators[:6+count])
                    dimension += len(orbit)*(len(words)-len(echelon(matrix)[1]))
            assert dimension == ((degree+1)**2 if count == 1 else 4*degree)


def point_matrix(relations, coords, reverse):
    matrix = sp.zeros(8, 4)
    for index, relation in enumerate(relations):
        for (a, b), value in relation:
            if reverse:
                a, b = b, a
            matrix[index, b] += value*coords[a]
    return matrix


def minors(matrix, size):
    for rows in combinations(range(matrix.rows), size):
        for cols in combinations(range(matrix.cols), size):
            block = matrix.extract(rows, cols)
            yield sp.expand(sum(
                (-1)**sum(a > b for j, a in enumerate(perm) for b in perm[j+1:]) *
                sp.prod(block[j, k] for j, k in enumerate(perm))
                for perm in permutations(range(size))))


def elliptic_equations(coords, kappa):
    a, b, c, d = coords
    return [a*c+kappa*(b*b+d*d), b*d+kappa*(a*a+c*c)]


def check_modular_graph():
    coords = sp.symbols("a b c d")
    kappa = ((ROOT-1)*49-ROOT)*pow(2, -1, PRIME) % PRIME
    assert kappa and (16*kappa**4-1) % PRIME
    elliptic = elliptic_equations(coords, kappa)
    for reverse in (False, True):
        matrix = point_matrix(modular_relations(), coords, reverse)
        for coord in coords:
            variables = [x for x in coords if x != coord]
            curve = [f.subs(coord, 1) for f in elliptic]
            chart = matrix.subs(coord, 1)
            curve_basis = sp.groebner(curve, *variables, modulus=PRIME)
            assert sp.groebner(list(minors(chart, 4)), *variables, modulus=PRIME) == curve_basis
            assert list(sp.groebner(curve+list(minors(chart, 3)), *variables, modulus=PRIME)) == [1]


def check_exact_containment():
    h, lam = sp.symbols("h lambda")
    d = (1-2*sp.I*lam)/3
    e = h*((1-sp.I)*lam+sp.I)
    x = h*((1+sp.I)*lam+sp.I)
    difference = (4*lam+2*sp.I)/3
    p, q = x-difference, x+difference
    coords = sp.symbols("a b c f")
    kappa = ((sp.I-1)*lam-sp.I)/2
    field_equations = (h*h-d, lam*lam+sp.I*lam-1)
    curve_basis = sp.groebner([*field_equations, *elliptic_equations(coords, kappa)],
                             *coords, h, lam, domain=QQ_I)
    field_basis = sp.groebner(field_equations, h, lam, domain=QQ_I)
    values = (h, d, e, 1, p, q)
    cuts = {source: [(word[2:], values[label]) for word, label in CLASSES.items()
                      if word[:2] == source] for source in INDEPENDENT}
    # h^4 is -1/3 on this orbit.
    normal = quadrics(h, p, q, lambda a, b: a/2 if b == 2 else -3*a/4)
    relations = [[(word, field_basis.reduce(sp.expand(value))[1]) for word, value in relation]
                 for relation in [cuts[source] for source in INDEPENDENT]+normal]
    for reverse in (False, True):
        matrix = point_matrix(relations, coords, reverse)
        for determinant in minors(matrix, 4):
            assert curve_basis.reduce(determinant)[1] == 0


if __name__ == "__main__":
    check_hilbert()
    check_modular_graph()
    check_exact_containment()
    print("The exceptional normal quotients match expected dimensions to degree six; the final point correspondence is elliptic.")
