"""Finite-field certificate for the critical values of the tetrahedral pencil.

Use the Laurent monomial basis on the graph of Cremona, putting s=1 on
the torus. All vector spaces consist of homogeneous pieces before the
substitution. The characteristic polynomial is returned in ascending order.
"""

from functools import lru_cache
from itertools import combinations, product

from flint import fmpz_mat, nmod_mat

PRIME = 1009
INDICES = range(4)


@lru_cache(maxsize=None)
def basis(degree):
    """Ordered exponents of monomials in degree m, after division by s^m."""
    return tuple(
        exponent
        for exponent in product(range(-degree, degree + 1), repeat=4)
        if sum(exponent) == 0 and sum(map(abs, exponent)) <= 2 * degree
    )


def coefficients(a=2, b=3, c=5):
    """Normalize the 01,02,03 coefficients and fill by reciprocity."""
    entries = dict(zip(combinations(INDICES, 2), (1, 1, 1, a, b, c)))
    entries.update({(j, i): pow(v, -1, PRIME) for (i, j), v in entries.items()})
    return entries


def minors(entries):
    for i, j in combinations(INDICES, 2):
        k, l = sorted(set(INDICES) - {i, j})
        yield (entries[i, k] * entries[j, l] - entries[i, l] * entries[j, k]) % PRIME


def reduction(degree, entries):
    """Rows for the three logarithmic derivatives and for the pencil form."""
    lower = basis(degree - 1)
    index = {v: j for j, v in enumerate(basis(degree))}
    relations = nmod_mat(3 * len(lower), len(index), PRIME)
    form = nmod_mat(len(lower), len(index), PRIME)
    for row, v in enumerate(lower):
        for (i, j), value in entries.items():
            w = tuple(v[k] + (k == i) - (k == j) for k in INDICES)
            col = index[w]
            if i:
                relations[3 * row + i - 1, col] = value
            if j:
                relations[3 * row + j - 1, col] = -value
            form[row, col] = value

    echelon, rank = relations.rref()
    pivots = {
        next(j for j in range(len(index)) if int(echelon[i, j])): i
        for i in range(rank)
    }
    free = [j for j in range(len(index)) if j not in pivots]
    quotient = nmod_mat(len(index), len(free), PRIME)
    for col, j in enumerate(free):
        quotient[j, col] = 1
        for k, row in pivots.items():
            quotient[k, col] = -echelon[row, j]
    assert (relations * quotient).rank() == 0
    return free, quotient, form


def critical_polynomial(entries):
    """Compute multiplication by L/s on the length-20 critical scheme."""
    if not all(minors(entries)):
        raise ValueError("There are boundary zeros of the logarithmic derivatives")
    source, _, _ = reduction(3, entries)
    target, quotient, form = reduction(4, entries)
    assert len(source) == len(target) == 20
    index = {v: j for j, v in enumerate(basis(4))}
    sections = [index[basis(3)[j]] for j in source]
    image = form * quotient
    s_matrix = nmod_mat([[quotient[i, j] for j in range(20)] for i in sections], PRIME)
    l_matrix = nmod_mat([[image[i, j] for j in range(20)] for i in source], PRIME)
    assert s_matrix.rank() == 20
    return (l_matrix * s_matrix.inv()).charpoly()


def boundary_gram():
    """Keep the four vertices, six edges and the face opposite 0."""
    vertices = [frozenset({i}) for i in INDICES]
    edges = [frozenset(edge) for edge in combinations(INDICES, 2)]
    nodes = vertices + edges + [frozenset({1, 2, 3})]

    def pair(left, right):
        if left == right:
            return -2
        return int(abs(len(left) - len(right)) == 1 and (left < right or right < left))

    return fmpz_mat([[pair(a, b) for a in nodes] for b in nodes])


if __name__ == "__main__":
    data = coefficients()
    f = critical_polynomial(data)
    print("minors", list(minors(data)))
    print("critical polynomial", [int(c) for c in f.coeffs()])
    print("gcd with derivative", f.gcd(f.derivative()))
    assert f.degree() == 20 and f.gcd(f.derivative()).degree() == 0
    gram = boundary_gram()
    normal = gram.snf()
    print("determinant and Smith entries", gram.det(), [normal[i, i] for i in range(11)])
