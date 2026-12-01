"""Eliminate both projective kernel directions at six nodal quadric input samples."""
from itertools import combinations, combinations_with_replacement
from random import Random

from sympy import GF, Poly, symbols
from sympy.polys.matrices import DomainMatrix

P = 701
FIELD = GF(P)
T = symbols("t")
PAIRS = list(combinations_with_replacement(range(6), 2))
QUADS = list(combinations_with_replacement(range(4), 2))
QUARTICS = list(combinations_with_replacement(range(4), 4))
SLOTS = {(i, j): PAIRS.index(tuple(sorted((i, j)))) for i in range(6) for j in range(6)}


def matrix(rows):
    return DomainMatrix.from_list(rows, FIELD).to_sparse()


def kernel(rows, width):
    reduced, pivots = matrix(rows).rref()
    reduced = reduced.to_list()
    result = []
    for j in range(width):
        if j not in pivots:
            vector = [int(k == j) for k in range(width)]
            for row, i in zip(reduced, pivots):
                vector[i] = -int(row[j]) % P
            result.append(vector)
    return result


def combine(weights, sections):
    return {key: sum(a*f.get(key, 0) for a, f in zip(weights, sections)) % P
            for key in set().union(*sections)}


def multiply(f, g):
    result = {}
    for (i, j), a in f.items():
        for (k, l), b in g.items():
            key = (i+k, j+l)
            result[key] = (result.get(key, 0) + a*b) % P
    return result


def chart(cone, slope, meeting, endpoint_equations=((3, 1, 7), (5, 6, 1)), weights=None):
    def monomials(k, order):
        return [(i, j) for j in range(k+1)
                for i in range(2*(k-j)+1 if cone else k+1)
                if order <= i+j <= 2*k-order]

    def value(j):
        return int(not cone or j == 0)

    terms = monomials(2, 1)
    y = [dict(zip(terms, v)) for v in kernel([[value(j) for i, j in terms]], len(terms))]
    jets = [[f.get((1, 0), 0) for f in y], [f.get((0, 1), 0) for f in y]]
    for axis in range(2):
        derivative = {}
        for i, j in terms:
            powers = (4-i-2*j, j) if cone else (2-i, 2-j)
            if sum(powers) == 1:
                derivative[i, j] = powers[axis]
        jets.append([sum(f[key]*n for key, n in derivative.items()) % P for f in y])

    terms = monomials(3, 2)
    constraints = [
        [value(j) for i, j in terms],
        [(i*int(j == 0)+slope*int(j == 1) if cone else i+slope*j) for i, j in terms],
        [endpoint_equations[0][j] if i+j == 2 else 0 for i, j in terms],
        [endpoint_equations[1][j if cone else 3-j] if i+j == 4 else 0 for i, j in terms],
    ]
    h = [dict(zip(terms, v)) for v in kernel(constraints, len(terms))]
    assert len(y) == len(h) == 6
    if weights is None:
        rng = Random(141)
        weights = [[rng.randrange(17) for _ in h] for _ in range(4)]
    w = [combine(row, h) for row in weights]
    if meeting:
        both = [[f[key] for f in h] for key in terms if sum(key) != 3]
        w[-1] = combine(kernel(both, len(h))[0], h)
    for orders, rank in [({2}, 2), ({4}, 2), ({2, 4}, 3 if meeting or slope == int(not cone) else 4)]:
        assert matrix([[f[key] for f in w] for key in terms if sum(key) in orders]).rank() == rank
    assert matrix([[f[key] for f in w] for key in terms]).rank() == 4
    return w, h, y, jets


def symmetric_solutions(w, y):
    quads = list(combinations_with_replacement(range(len(w)), 2))
    pairs = list(combinations_with_replacement(range(len(y)), 2))
    block = len(quads)
    width = block*len(pairs)
    products = [multiply(f, multiply(w[i], w[j])) for f in y for i, j in quads]
    coefficients = [[f.get(key, 0) for f in products] for key in sorted(set().union(*products))]
    rows = []
    for axis in range(len(y)):
        for coeff in coefficients:
            row = [0]*width
            for j in range(len(y)):
                offset = block*pairs.index(tuple(sorted((axis, j))))
                row[offset:offset+block] = coeff[block*j:block*(j+1)]
            rows.append(row)
    return kernel(rows, width)


def contract(solutions, jet):
    return [[sum(jet[b]*v[10*SLOTS[a, b]+j] for b in range(6)) % P for v in solutions]
            for a in range(6) for j in range(10)]


def pencil(a, b, t):
    return [[(x+t*y) % P for x, y in zip(left, right)] for left, right in zip(a, b)]


def minor_polynomial(a, b, rows, cols):
    degree = len(rows)
    values = [int(matrix([[(a[i][j]+k*b[i][j]) % P for j in cols] for i in rows]).det())
              for k in range(degree+1)]
    poly = Poly(0, T, modulus=P)
    binomial = Poly(1, T, modulus=P)
    for k in range(degree+1):
        poly += binomial*values[0]
        values = [(v-u) % P for u, v in zip(values, values[1:])]
        binomial *= Poly(T-k, T, modulus=P)*pow(k+1, -1, P)
    return poly


def candidate_directions(a, b, expected):
    width = len(a[0])
    size = width-3
    assert matrix(b).rank() >= size  # direction at infinity
    rng = Random(199)
    common = Poly(0, T, modulus=P)
    for t in range(15):
        ids = list(range(len(a)))
        cols = list(range(width))
        rng.shuffle(ids)
        rng.shuffle(cols)
        evaluated = pencil(a, b, t)
        pivots = matrix([evaluated[i] for i in ids]).transpose().rref()[1]
        rows = [ids[k] for k in pivots[:size]]
        assert len(rows) == size
        pivots = matrix([[evaluated[i][j] for j in cols] for i in rows]).rref()[1]
        chosen = [cols[k] for k in pivots[:size]]
        common = common.gcd(minor_polynomial(a, b, rows, chosen))
        if common.degree() <= 2:
            break
    assert common.monic() == Poly((T-expected[0])*(T-expected[1]), T, modulus=P)
    return expected


def quartic_rank(vector):
    entries = [vector[k:k+10] for k in range(0, 210, 10)]
    indices = [[QUARTICS.index(tuple(sorted(u+v))) for v in QUADS] for u in QUADS]
    equations = []
    for a, b in combinations(range(6), 2):
        for c, d in combinations(range(6), 2):
            ac, bd, ad, bc = [entries[SLOTS[i, j]] for i, j in [(a, c), (b, d), (a, d), (b, c)]]
            row = [0]*35
            for i in range(10):
                for j in range(10):
                    row[indices[i][j]] += ac[i]*bd[j]-ad[i]*bc[j]
            equations.append(row)
    return matrix(equations).rank()


def verify():
    for cone in (False, True):
        for slope, meeting in [(3, False), (3, True), (int(not cone), False)]:
            w, _, y, jets = chart(cone, slope, meeting)
            solutions = symmetric_solutions(w, y)
            assert len(solutions) == (12 if slope == int(not cone) else 11)
            a, b, c, d = [contract(solutions, jet) for jet in jets]
            for t in candidate_directions(a, b, (97, 371)):
                for u in candidate_directions(c, d, (518, 606)):
                    joint = kernel(pencil(a, b, t)+pencil(c, d, u), len(solutions))
                    assert len(joint) == 1
                    vector = [sum(q*v for q, v in zip(joint[0], col)) % P for col in zip(*solutions)]
                    assert quartic_rank(vector) == 20
    print("Six inputs, both full projective direction pencils, 24 joint kernels: quartic rank 20.")


if __name__ == "__main__":
    verify()
