"""Certify the generic parameter identifications on the diagonal pure-square curve."""

from collections import Counter, defaultdict
from itertools import product

import numpy as np
import sympy as sp

from verify_central_pbw_support_zero_pure_square_family import word_classes


def conic_coefficients():
    order = (0, 1, 3, 2)
    degrees = (1, 2, 2, 0, 0, 0)
    return {
        tuple(order.index(letter) for letter in word): degrees[label]
        for word, label in word_classes().items()
    }


def check_explicit_generators(coefficients):
    # D = diag(zeta^(j^2)), with zeta a primitive eighth root.
    exponents = {0: 6, 1: 4, 2: 2}
    for word, degree in coefficients.items():
        assert sum(j*j for j in word) % 8 == exponents[degree]

    # M = (1+i)I + (1-i)B^2 acts in all four positions.
    transformed = defaultdict(lambda: 0)
    for word, degree in coefficients.items():
        for mask in product(range(2), repeat=4):
            target = tuple((j + 2*bit) % 4 for j, bit in zip(word, mask))
            count = sum(mask)
            transformed[target, degree] += (1+sp.I)**(4-count) * (1-sp.I)**count
    for word in product(range(4), repeat=4):
        for degree in range(3):
            expected = 16 if coefficients.get(word) == 2-degree else 0
            assert sp.expand(transformed[word, degree]) == expected


def modular_normalizer_lifts(prime, zeta):
    identity = np.eye(4, dtype=np.int64)
    root = zeta*zeta % prime
    fourier = np.array([[pow(root, j*k, prime) for k in range(4)] for j in range(4)])
    phase = np.diag([pow(zeta, j*j, prime) for j in range(4)])
    generators = (
        ("F", np.array([[0, 1], [-1, 0]]), fourier),
        ("D", np.array([[1, 1], [0, 1]]), phase),
    )

    def key(matrix):
        return tuple((matrix % 4).flat)

    representatives = {key(np.eye(2, dtype=np.int64)): ("", identity)}
    queue = list(representatives)
    for label in queue:
        word, matrix = representatives[label]
        for name, action, lift in generators:
            image = key(action @ np.array(label).reshape((2, 2)))
            if image not in representatives:
                representatives[image] = (name + word, lift @ matrix % prime)
                queue.append(image)
    assert len(representatives) == 48
    return representatives


def modular_representatives(prime, zeta):
    representatives = modular_normalizer_lifts(prime, zeta)
    return [
        representative for label, representative in representatives.items()
        if label < tuple(-entry % 4 for entry in label)
    ]


def cyclotomic_product(left, right, multiply):
    """Multiply arrays with final axis giving coefficients modulo zeta^4 + 1."""
    sample = multiply(left[..., 0], right[..., 0])
    result = np.zeros(sample.shape + (4,), dtype=np.int64)
    for a, b in product(range(4), repeat=2):
        sign = 1 if a+b < 4 else -1
        result[..., (a+b) % 4] += sign * multiply(left[..., a], right[..., b])
    return result


def exact_lift(word):
    basis = np.concatenate((np.eye(4, dtype=np.int64), -np.eye(4, dtype=np.int64)))
    fourier = np.array([[basis[(2*j*k) % 8] for k in range(4)] for j in range(4)])
    phase = np.array([[basis[j*j % 8] if j == k else np.zeros(4, dtype=np.int64)
                       for k in range(4)] for j in range(4)])
    lift = np.eye(4, dtype=np.int64)[..., None] * basis[0]
    for letter in reversed(word):
        lift = cyclotomic_product(fourier if letter == "F" else phase, lift, np.matmul)
    return lift


def check_exact_exception(word, indices, centralizer, coefficients, pivots, sign):
    basis = np.concatenate((np.eye(4, dtype=np.int64), -np.eye(4, dtype=np.int64)))
    matrix = exact_lift(word)
    lifts = [matrix] + [np.einsum("ajp,jk->akp", matrix, centralizer[index])
                        for index in indices]
    roots = (0, 4) if sign == -1 else (2, 6)
    for exponent in roots:
        image = np.zeros((4, 4, 4, 4, 4), dtype=np.int64)
        for letters, degree in coefficients.items():
            image[letters] = basis[exponent*degree % 8]
        for axis, lift in enumerate(lifts):
            image = np.moveaxis(image, axis, 0)
            image = cyclotomic_product(lift, image, lambda a, b: np.tensordot(a, b, axes=1))
            image = np.moveaxis(image, 0, axis)
        flat = image.reshape((256, 4))
        a, b, c = flat[pivots]
        for letters in product(range(4), repeat=4):
            degree = coefficients.get(letters)
            expected = (a, b, c)[degree] if degree is not None else 0
            assert np.all(image[letters] == expected)
        assert np.all(cyclotomic_product(a, c, np.multiply) ==
                      cyclotomic_product(b, b, np.multiply))


def modular_upper_bound(coefficients):
    prime, zeta = 97, 33
    assert pow(zeta, 4, prime) == prime - 1
    representatives = modular_representatives(prime, zeta)
    assert len(representatives) == 24
    identity = np.eye(4, dtype=np.int64)
    clock_squared = np.diag([1, -1, 1, -1])
    shift_squared = np.roll(identity, 2, axis=0)
    centralizer = (identity, clock_squared, shift_squared, clock_squared @ shift_squared)
    conic = np.zeros((4, 4, 4, 4, 3), dtype=np.int64)
    for word, degree in coefficients.items():
        conic[word + (degree,)] = 1
    flat = conic.reshape((256, 3))
    pivots = [np.flatnonzero(flat[:, degree])[0] for degree in range(3)]
    preserving = set()
    exceptions = Counter()
    h = sp.Symbol("h")
    for word, matrix in representatives:
        for indices in product(range(4), repeat=3):
            lifts = [matrix] + [matrix @ centralizer[index] % prime for index in indices]
            image = np.einsum("ai,bj,ck,dl,ijklm->abcdm", *lifts, conic,
                              optimize=True).reshape((256, 3)) % prime
            action = image[pivots]
            residual = (image - flat @ action) % prime
            def polynomial(row):
                return sp.Poly.from_list(list(map(int, row[::-1])), h, modulus=prime)

            a, b, c = map(polynomial, action)
            equation = a*c - b*b
            polynomials = [polynomial(row) for row in np.unique(residual, axis=0) if any(row)]
            if equation:
                polynomials.append(equation)
            if not polynomials:
                preserving.add((word, indices))
                continue
            assert any(residual[:, 2]) or equation.degree() == 4
            common = polynomials[0]
            for poly in polynomials[1:]:
                common = sp.gcd(common, poly)
                if common.degree() == 0:
                    break
            if common.degree() == 0:
                exceptions[0] += 1
                continue
            sign = int(common.monic().nth(0))
            assert sign in (-1, 1) and common.monic().as_expr() == h*h + sign
            check_exact_exception(word, indices, centralizer, coefficients, pivots, sign)
            exceptions[sign] += 1
    assert exceptions == {0: 1416, -1: 56, 1: 56}
    assert preserving == {
        (word, (0, 0, 0)) for word in
        ("", "D", "DD", "DDD", "DFDDF", "FDDFFF", "FDDFDFF", "DDFDDFFF")
    }


def check_commutative_dual(coefficients):
    h, a, b, c, d = sp.symbols("h a b c d")
    # The input word labels are in order (0, 1, 3, 2).
    variables = (a+b, c+d, a-b, c-d)
    quartic = sum(h**degree * sp.prod(variables[index] for index in word)
                  for word, degree in coefficients.items())
    plus, minus = h*h+1, h*h-1
    assert sp.expand(quartic - 8*h*(a**4-b**4+c**4-d**4) -
                     24*(plus*(a*a*c*c+b*b*d*d) +
                         minus*(a*a*d*d+b*b*c*c))) == 0

    block = sp.Matrix([[2*h, 0, plus, minus], [0, -2*h, minus, plus],
                       [plus, minus, 2*h, 0], [minus, plus, 0, -2*h]])
    squares = (a, b, c, d)
    coefficients = sp.Poly(quartic, *squares)
    expected = (9*(2+h*h+h**-2), 9*(2-h*h-h**-2))
    for j, k in product(range(2), range(2, 4)):
        mixed = coefficients.coeff_monomial(squares[j]**2 * squares[k]**2)
        pure = sp.prod(coefficients.coeff_monomial(squares[index]**4) for index in (j, k))
        assert sp.cancel(mixed**2 / pure - expected[(j+k) % 2]) == 0

    assert block.rank() == 2
    assert (block * sp.Matrix([[-plus, -minus], [minus, plus],
                                [2*h, 0], [0, 2*h]])).applyfunc(sp.expand).is_zero_matrix


if __name__ == "__main__":
    coefficients = conic_coefficients()
    check_explicit_generators(coefficients)
    modular_upper_bound(coefficients)
    check_commutative_dual(coefficients)
    matrix = sp.zeros(16)
    for a, b, c, d in coefficients:
        matrix[4*a+b, 4*c+d] = 1
    assert matrix.rank() == 4
    print("Eight conic-preserving candidates; all other intersections lie on h^4 = 1 (rank four).")
