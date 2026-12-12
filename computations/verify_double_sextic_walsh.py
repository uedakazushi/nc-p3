"""Double and triple points, cofactor products and rank differential at the split Walsh point."""
from itertools import combinations_with_replacement, permutations, product
from math import prod

from flint import nmod_mat
from verify_three_exterior_spaces import K, P, S, coordinates, kernel, matrices, one
from verify_configuration_intersections import change_of_square_coordinates


def derivative(point, monomial, *indices):
    factors = list(monomial)
    value = 1
    for i in indices:
        value *= factors.count(i)
        if not value:
            return 0
        factors.remove(i)
    return value * prod(point[j] for j in factors) % P


def cofactors(change, sextics):
    # Columns are signed deletion minors, in the same pair order as the squares.
    index = {mon: i for i, mon in enumerate(sextics)}
    pos = {pair: i for i, pair in enumerate(S)}
    columns = []
    for i, j in S:
        coeffs = [0] * len(sextics)
        rows = [t for t in K if t != i]
        for cols in permutations(t for t in K if t != j):
            sign = (-1)**(i + j + sum(a > b for h, a in enumerate(cols) for b in cols[h+1:]))
            entries = [pos[tuple(sorted(pair))] for pair in zip(rows, cols)]
            for a, b, c in product(range(10), repeat=3):
                k = index[tuple(sorted(S[a] + S[b] + S[c]))]
                coeffs[k] += sign * int(change[a, entries[0]]) * int(change[b, entries[1]]) * int(change[c, entries[2]])
        columns.append([x % P for x in coeffs])
    return nmod_mat(columns, P).transpose()


def check(points, opposite):
    sextics = list(combinations_with_replacement(K, 6))
    octics = list(combinations_with_replacement(K, 8))
    def jets(basis):
        return nmod_mat([[derivative(x, q, i) for q in basis] for x in points for i in K], P)
    d = jets(sextics)
    assert d.rank() == 74 and jets(octics).rank() == 80
    f = cofactors(change_of_square_coordinates(points, opposite, P), sextics)
    assert f.rank() == 10 and (d*f).rank() == 0
    index = {q: i for i, q in enumerate(octics)}
    multiples = []
    for pair in S:
        dest = [index[tuple(sorted(q + pair))] for q in sextics]
        for form in f.transpose().tolist():
            row = [0] * len(octics)
            for k, value in zip(dest, form):
                row[k] = value
            multiples.append(row)
    mult = nmod_mat(multiples, P)
    assert mult.rank() == 85 and (jets(octics)*mult.transpose()).rank() == 0

    dual = kernel(d.transpose()).tolist()
    jac = []
    for p, x in enumerate(points):
        left = nmod_mat(dual[4*p:4*p+4], P).transpose()
        for j in K:
            h = nmod_mat([[derivative(x, q, i, j) for q in sextics] for i in K], P)
            jac.append((left*h*f).entries())
    assert nmod_mat(jac, P).rank() == 30
    print("PASS F_53: sextic 74, octic 80, cofactors 10, multiples 85, differential 30")

    # The second derivatives determine the entire jet of order two by Euler.
    triple = nmod_mat([[derivative(x, q, i, j) for q in octics]
                       for x in points for i, j in S], P)
    assert triple.rank() == 164
    line = kernel(triple)
    left_kernel = kernel(triple.transpose()).tolist()
    changes = []
    for p, x in enumerate(points):
        left = nmod_mat(left_kernel[10*p:10*p+10], P).transpose()
        for k in K:
            h = nmod_mat([[derivative(x, q, i, j, k) for q in octics] for i, j in S], P)
            changes.append((left*h*line).entries())
    assert nmod_mat(changes, P).rank() == 30
    print("PASS F_53: triple octic 164, differential 30")


def main():
    assert P == 53 and __debug__
    u, v, w = coordinates()
    _, second = matrices()
    z = [one(nmod_mat([[sum(a[i]*second[j, 4*i+l] for i in K) for l in K]
                       for j in range(16)], P)) for a in u]
    for first, other in ((u, w), (v, z), (w, u), (z, v)):
        check(first, other)


if __name__ == "__main__":
    main()
