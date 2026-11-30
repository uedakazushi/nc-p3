"""Exact modular certificates on the eleven tangent strata of the five-centre chart."""

from itertools import combinations, combinations_with_replacement
from random import Random

from sympy import Matrix, symbols

PRIME = 1009
PAIRS = list(combinations_with_replacement(range(4), 2))
KNOTS = list(zip(range(5), [0, 1, 4, 2, 7]))


def row_basis(rows):
    """Return normalized independent echelon rows over the prime field."""
    pivots = {}
    for row in rows:
        row = [v % PRIME for v in row]
        for j in sorted(pivots):
            if row[j]:
                a = row[j]
                row = [(u-a*v) % PRIME for u, v in zip(row, pivots[j])]
        if any(row):
            j = next(i for i, val in enumerate(row) if val)
            inverse = pow(row[j], -1, PRIME)
            pivots[j] = [a*inverse % PRIME for a in row]
    return pivots


def kernel_vector(pivots, size):
    assert len(pivots) == size-1
    vector = [0]*size
    free = next(i for i in range(size) if i not in pivots)
    vector[free] = 1
    for i in sorted(pivots, reverse=True):
        vector[i] = -sum(a*b for a, b in zip(pivots[i][i+1:], vector[i+1:])) % PRIME
    return vector


def graph_rows(x, y):
    monomials = [x[i]*x[j] % PRIME for i, j in PAIRS]
    for i in range(4):
        row = []
        for a, b in PAIRS:
            value = (y[b] if i == a else 0) + (y[a] if i == b and a != b else 0)
            row.extend(value*m for m in monomials)
        yield row


def quartic_values(vector, x):
    monomials = [x[i]*x[j] % PRIME for i, j in PAIRS]
    n = [[0]*4 for _ in range(4)]
    for k, (i, j) in enumerate(PAIRS):
        n[i][j] = n[j][i] = sum(v*m for v, m in zip(vector[10*k:10*k+10], monomials)) % PRIME
    indices = list(combinations(range(4), 2))
    return [n[i][k]*n[j][l]-n[i][l]*n[j][k] for i, j in indices for k, l in indices]


def certificate(samples, probes):
    pivots = row_basis(row for x, y in samples for row in graph_rows(x, y))
    vector = kernel_vector(pivots, 100)
    return len(row_basis(quartic_values(vector, x) for x in probes))


def interpolation(a, b):
    z, w = symbols("z w")
    monomials = [z**i*w**j for i in range(a+1) for j in range(b+1)]
    evaluation = Matrix([[m.subs({z:x, w:y}) for m in monomials] for x, y in KNOTS])
    columns = evaluation.rref()[1]
    inverse = evaluation[:, columns].inv()
    kernel = evaluation.nullspace()[0]
    return ([sum(v*m for v, m in zip(kernel, monomials))] +
            [sum(monomials[c]*inverse[j, i] for j, c in enumerate(columns)) for i in range(5)])


def evaluate(poly, x, y):
    z, w = symbols("z w")
    num, den = poly.subs({z:x, w:y}).as_numer_denom()
    return int(num)*pow(int(den) % PRIME, -1, PRIME) % PRIME


def run():
    z, w = symbols("z w")
    for four in combinations(KNOTS, 4):
        assert Matrix([[1, x, y, x*y] for x, y in four]).det() % PRIME
    A, *V = interpolation(1, 2)
    B, *U = interpolation(2, 1)
    jac = A.diff(z)*B.diff(w)-A.diff(w)*B.diff(z)
    assert all(evaluate(jac, x, y) for x, y in KNOTS)
    rng = Random(1145)
    projection = [[rng.randrange(-9, 10) for _ in range(6)] for _ in range(4)]
    assert len(row_basis(projection)) == 4
    source = [(rng.randrange(PRIME), rng.randrange(PRIME)) for _ in range(55)]
    probes = [[rng.randrange(PRIME) for _ in range(4)] for _ in range(55)]
    data = []
    for x, y in source:
        a, b, *uv = [evaluate(f, x, y) for f in [A, B, *U, *V]]
        data.append((a, b, uv[:5], uv[5:], [a, a*x, b, b*y]))
    count = 0
    for left, right in combinations_with_replacement(range(5), 2):
        if left + right > 5:
            continue
        lam = [0 if i < left else i+1 for i in range(5)]
        mu = [0 if left <= i < left+right else 2*i+3 for i in range(5)]
        samples = []
        for a, b, u, v, kernel in data:
            full = [a*b] + [m*a*t-l*b*s for m, l, t, s in zip(mu, lam, u, v)]
            x = [sum(c*t for c, t in zip(row, full)) % PRIME for row in projection]
            samples.append((x, kernel))
        assert certificate(samples, probes) == 20
        count += 1
    assert count == 11
    print("Verified 11 tangent strata: graph rank 99, quartic minor rank 20 in each")


if __name__ == "__main__":
    run()
