"""Certify quartic-rank exclusion on 24 complete projection pencils, including their boundary."""
from itertools import combinations, combinations_with_replacement
from random import Random

import numpy as np
from sympy import Poly

from verify_sectional_seventeen_nodal_cubic_direction_incidence import (
    P, QUADS, T, chart, combine, kernel, matrix, multiply, symmetric_solutions,
)

FIVE_QUADS = list(combinations_with_replacement(range(5), 2))


def derivative(solutions, axis):
    rows = []
    for j in range(10):
        for a in range(5):
            k = FIVE_QUADS.index(tuple(sorted((a, axis))))
            rows.append([(1 + (a == axis))*v[15*j+k] % P for v in solutions])
    return rows


def generator(left, right):
    """Solve the six coefficient equations plus the endpoint for a quintic polynomial vector."""
    width = len(left[0])
    rows = []
    for k in range(7):
        for a, b in zip(left, right):
            row = [0]*(6*width)
            if k < 6:
                row[k*width:(k+1)*width] = a
            if k:
                row[(k-1)*width:k*width] = b
            rows.append(row)
    vectors = kernel(rows, 6*width)
    assert len(vectors) == 1
    return np.array(vectors[0], dtype=np.int64).reshape((6, width))


def determinants(squares):
    """Simultaneous Gaussian elimination on small square matrices over the prime field."""
    work = squares.copy() % P
    count, size, _ = work.shape
    samples = np.arange(count)
    result = np.ones(count, dtype=np.int64)
    for j in range(size):
        pivots = j + np.argmax(work[:, j:, j] != 0, axis=1)
        value = work[samples, pivots, j]
        result = result*np.where(pivots == j, value, -value) % P
        old = work[samples, j, :].copy()
        work[samples, j, :] = work[samples, pivots, :]
        work[samples, pivots, :] = old
        inverses = np.array([pow(int(x), P-2, P) for x in value])
        factors = work[:, j+1:, j]*inverses[:, None] % P
        work[:, j+1:, j+1:] = (work[:, j+1:, j+1:] - factors[:, :, None]*work[:, None, j, j+1:]) % P
    return list(map(int, result))


def interpolate(values):
    """Newton forward differences at 0,...,d with d strictly below P."""
    coeff = [0]*len(values)
    binomial = [1]
    for i in range(len(coeff)):
        for j, a in enumerate(binomial):
            coeff[j] = (coeff[j]+a*values[0]) % P
        inverse = pow(i+1, -1, P)
        binomial = [(a-i*b)*inverse % P for a, b in zip([0]+binomial, binomial+[0])]
        values = [(v-u) % P for u, v in zip(values, values[1:])]
    return Poly.from_list(list(reversed(coeff)), T, modulus=P)


def minor_gcd(samples, rank, rng, expected):
    # The last sample is homogeneous evaluation at infinity. Interpolate full determinants.
    assert matrix(samples[-1].tolist()).rank() >= rank
    common = Poly(0, T, modulus=P)
    for value in range(12):
        rows = list(range(samples.shape[1]))
        cols = list(range(samples.shape[2]))
        rng.shuffle(rows)
        rng.shuffle(cols)
        point = samples[value]
        pivots = matrix(point[rows, :].tolist()).transpose().rref()[1]
        if len(pivots) < rank:
            continue
        chosen = [rows[k] for k in pivots[:rank]]
        pivots = matrix(point[chosen, :][:, cols].tolist()).rref()[1]
        other = [cols[k] for k in pivots[:rank]]
        common = common.gcd(interpolate(determinants(samples[:-1, chosen, :][:, :, other])))
        if common.monic() == expected:
            break
    assert common.monic() == expected


def quartic_samples(vector, rng):
    # Entries have parameter degree five, hence a 16-row minor of quartics has degree at most 160.
    powers = [[pow(t, k, P) for k in range(6)] for t in range(161)]+[[0]*5+[1]]
    entries = (np.array(powers) @ vector % P).reshape((-1, 10, 15))
    probes = [[rng.randrange(P) for _ in range(5)] for _ in range(38)]
    quadrics = np.array([[x[i]*x[j] % P for i, j in FIVE_QUADS] for x in probes])
    values = entries @ quadrics.T % P
    slot = {(i, j): QUADS.index(tuple(sorted((i, j)))) for i in range(4) for j in range(4)}
    indices = list(combinations(range(4), 2))
    return np.stack([values[:, slot[a, c]]*values[:, slot[b, d]] -
                     values[:, slot[a, d]]*values[:, slot[b, c]]
                     for a, b in indices for c, d in indices], axis=1) % P


def verify_flag(inputs, y, expected_dimension=16):
    products = [multiply(f, w) for f in y for w in inputs]
    linear = kernel([[f.get(k, 0) for f in products] for k in sorted(set().union(*products))], 20)
    assert len(linear) == 4
    a, b = [np.array([[v[5*j+i] for v in linear] for j in range(4)]) for i in (3, 4)]
    branch = interpolate(determinants(np.stack([a+t*b for t in range(5)]))).monic()
    assert branch.degree() == 4 and branch.gcd(branch.diff()).degree() == 0

    solutions = symmetric_solutions(inputs, y)
    assert len(solutions) == expected_dimension
    left, right = [derivative(solutions, axis) for axis in (3, 4)]
    pivots = matrix([a+b for a, b in zip(left, right)]).transpose().rref()[1]
    left, right = [[m[j] for j in pivots] for m in (left, right)]
    a, b = np.array(left), np.array(right)
    rng = Random(945)
    minor_gcd(np.stack([a+t*b for t in range(expected_dimension)]+[b]) % P, expected_dimension-1, rng, Poly(1, T, modulus=P))
    vector = generator(left, right) @ np.array(solutions) % P
    coefficient_gcd = Poly(0, T, modulus=P)
    for column in vector.T:
        coefficient_gcd = coefficient_gcd.gcd(Poly.from_list(list(map(int, reversed(column))), T, modulus=P))
    assert coefficient_gcd.degree() == 0 and np.any(vector[-1])
    minor_gcd(quartic_samples(vector, rng), 16, rng, branch**16)


def verify():
    for cone in (False, True):
        for slope, meeting in [(3, False), (3, True), (int(not cone), False)]:
            w, h, y, jets = chart(cone, slope, meeting)
            rng = Random(485)
            inputs = w+[combine([rng.randrange(27) for _ in h], h)]
            if meeting:
                inputs[1], inputs[3] = inputs[3], inputs[1]
            keys = sorted(set().union(*inputs))
            assert matrix([[f[k] for f in inputs] for k in keys]).rank() == 5
            for t in (97, 371):
                for u in (518, 606):
                    directions = [[(x+v*z) % P for x, z in zip(a, b)]
                                  for v, a, b in [(t, *jets[:2]), (u, *jets[2:])]]
                    verify_flag(inputs, [combine(c, y) for c in kernel(directions, 6)])
    print("24 whole input pencils: simple linear-syzygy quartic, saturated minor gcd one, infinity checked.")


if __name__ == "__main__":
    verify()
