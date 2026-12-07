"""Check fixed points of the 192 parameter transformations on the nonquantum rank-eight open."""

from collections import Counter

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix


I = sp.I
D = sp.diag(-I, -1, -1, 1, 1, 1)
R = sp.diag(1, -1, 1, -1, 1, 1)
S = sp.eye(6)[[0, 3, 2, 1, 5, 4], :]
F = sp.Matrix([[0, 0, -2, 0, 1, 1], [0, -2*I, 0, 2*I, -1, 1],
               [-4, 0, 2, 0, 1, 1], [0, 2*I, 0, -2*I, -1, 1],
               [4, -4, 2, -4, 1, 1], [4, 4, 2, 4, 1, 1]]) / 4
GENERATORS = dict(zip("DRSF", (D, R, S, F)))
REPRESENTATIVES = (
    "D", "F", "R", "DD", "DF", "DS", "FF", "FR", "DDD", "DFF", "DSD",
    "FFF", "RDD", "DDDF", "DFFD", "FFFR", "FFSR", "FDDFR", "FDSDF",
)


def matrix_for(word):
    matrix = sp.eye(6)
    for letter in word:
        matrix = (matrix * GENERATORS[letter]).applyfunc(sp.expand)
    return matrix


def check_conjugacy_and_orbit():
    prime, root = 193, 81
    assert root*root % prime == prime-1

    def reduce_scalar(entry):
        real, imag = map(sp.Rational, entry.as_real_imag())
        return sum(mult * int(part.p) * pow(int(part.q), -1, prime)
                   for mult, part in ((1, real), (root, imag))) % prime

    def reduce_matrix(matrix):
        return np.array(matrix.applyfunc(reduce_scalar).tolist(), dtype=np.int64)

    def canonical(matrix):
        matrix %= prime
        first = int(matrix.flat[np.flatnonzero(matrix)[0]])
        return tuple((matrix * pow(first, -1, prime) % prime).flat)

    generators = [reduce_matrix(g) for g in GENERATORS.values()]
    inverses = [reduce_matrix(g.inv()) for g in GENERATORS.values()]
    identity = canonical(np.eye(6, dtype=np.int64))
    group = {identity}
    queue = [identity]
    for key in queue:
        current = np.array(key).reshape(6, 6)
        for generator in generators:
            image = canonical(generator @ current)
            if image not in group:
                group.add(image)
                queue.append(image)
    assert len(group) == 192

    covered = {identity}
    counts = Counter()
    for word in REPRESENTATIVES:
        key = canonical(reduce_matrix(matrix_for(word)))
        assert key in group and key not in covered
        conjugates = {key}
        queue = [key]
        for entry in queue:
            current = np.array(entry).reshape(6, 6)
            for generator, inverse in zip(generators, inverses):
                image = canonical(generator @ current @ inverse)
                if image not in conjugates:
                    conjugates.add(image)
                    queue.append(image)
        covered.update(conjugates)
        counts[word] = len(conjugates)
    assert covered == group and counts["DF"] == 32

    point = np.array([68, 185, 77, 1, 178, 95], dtype=np.int64)
    eigenvalue = 49
    assert (eigenvalue**2 + root*eigenvalue - 1) % prime == 0
    h, d, e, _, p, q = map(int, point)
    assert h*h % prime == d == (1-2*root*eigenvalue)*pow(3, -1, prime) % prime
    assert e == h*((1-root)*eigenvalue+root) % prime
    center = h*((1+root)*eigenvalue+root) % prime
    difference = (4*eigenvalue+2*root)*pow(3, -1, prime) % prime
    assert (center-p) % prime == (q-center) % prime == difference
    assert (2*eigenvalue+root) % prime and 2*h % prime
    assert np.all((reduce_matrix(D*F) @ point - eigenvalue*point) % prime == 0)
    assert len({canonical(np.array(key).reshape(6, 6) @ point) for key in group}) == 64


def open_factors(h, d, p, q):
    return (h, p+q, p-q, d-1, d+1, 4*h*h-(p+q)**2, 4*h*h+(p+q)**2)


def check_gaussian_eigenvalues():
    field = sp.QQ.algebraic_field(I)
    for word in REPRESENTATIVES:
        matrix = matrix_for(word)
        for scalar in (1, -1, I, -I):
            linear = DomainMatrix.from_Matrix(matrix - scalar*sp.eye(6)).convert_to(field)
            basis = linear.nullspace().to_Matrix().T
            usable = [j for j in range(basis.cols) if basis[3, j] != 0]
            if not usable:
                continue
            pivot = usable[0]
            origin = basis[:, pivot]/basis[3, pivot]
            directions = [basis[:, j] - basis[3, j]*origin
                          for j in range(basis.cols) if j != pivot]
            parameters = sp.symbols(f"u:{len(directions)}")
            point = origin + sum((t*v for t, v in zip(parameters, directions)), sp.zeros(6, 1))
            h, d, e, _, p, q = map(sp.expand, point)
            factors = tuple(map(sp.expand, open_factors(h, d, p, q)))
            if 0 in factors:
                continue
            conditions = [sp.expand(value) for value in (h*h-d, e*(p+q)-2*d,
                                                          p*q+e*e-1-d*d)]
            if not parameters:
                assert any(conditions)
                continue
            inverse = sp.Symbol("inverse")
            basis = sp.groebner(conditions + [inverse*sp.prod(factors)-1],
                               inverse, *parameters, domain=field)
            assert list(basis) == [1], (word, scalar, basis)


def check_quadratic_eigenvalues():
    h, d, e, p, q, scalar = variables = sp.symbols("h d e p q scalar")
    point = sp.Matrix([h, d, e, 1, p, q])
    minus, plus = scalar**2+I*scalar-1, scalar**2-I*scalar-1
    for word in REPRESENTATIVES:
        polynomial = matrix_for(word).charpoly(scalar).as_expr()
        for root in (1, -1, I, -I):
            factor = scalar-root
            while sp.rem(polynomial, factor, scalar, extension=I) == 0:
                polynomial = sp.div(polynomial, factor, scalar, extension=I)[0]
        expected = {"DF": minus**2, "DDDF": minus*plus}.get(word, 1)
        assert sp.expand(polynomial-expected) == 0

    for polynomial in (minus, plus):
        linear = list((D**3*F-scalar*sp.eye(6))*point)
        basis = sp.groebner(linear+[polynomial], *variables, extension=I)
        assert basis.reduce(h)[1] == 0

    conditions = list((D*F-scalar*sp.eye(6))*point)
    conditions += [minus, h*h-d, e*(p+q)-2*d, p*q+e*e-1-d*d]
    center = h*((1+I)*scalar+I)
    difference = (4*scalar+2*I)/3
    expected = [minus, h*h-d, d-(1-2*I*scalar)/3,
                e-h*((1-I)*scalar+I), p-center+difference, q-center-difference]
    assert sp.groebner(conditions, *variables, extension=I) == sp.groebner(
        expected, *variables, extension=I)
    excluded = sp.prod(open_factors(h, d, p, q))
    assert list(sp.groebner(expected+[excluded], *variables, extension=I)) == [1]


if __name__ == "__main__":
    check_conjugacy_and_orbit()
    check_gaussian_eigenvalues()
    check_quadratic_eigenvalues()
    print("A single 64-point orbit has nontrivial normalizer stabilizer C3 modulo K.")
