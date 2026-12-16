"""Check the two opposite contraction matrices, before Frobenius reconstruction."""
from itertools import combinations, permutations, product
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat
import sympy as sp

from finite_rank_recognition import (
    evaluation_cubics, finite_edge_by_minors, finite_window, maximal_minors,
    minor_cokernel, monomials, sparse,
)
from verify_finite_rank_recognition import symmetric_sample
from verify_positive_rank_recognition import singular_extension, skew

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from check_rank_z_one_boundary_family import family, normal_form_tensor


def reversal(rows):
    return [{4*(k % 4)+k//4: c for k, c in r.items()} for r in rows]


def coefficient_rows(matrix, j):
    """Minors of a matrix of linear forms, given by sparse coefficient lists."""
    result = []
    cols = {m: i for i, m in enumerate(monomials(j))}
    for rows in combinations(matrix, j):
        for subset in combinations(range(4), j):
            row = [fmpq(0)] * len(cols)
            for perm in permutations(subset):
                sign = (-1)**sum(a > b for a, b in combinations(perm, 2))
                for term in product(*(r[k] for r, k in zip(rows, perm))):
                    index = cols[tuple(sorted(k for k, c in term))]
                    c = sign
                    for _, a in term:
                        c *= a
                    row[index] += c
            if any(row):
                result.append(row)
    return result


def evaluated(edge):
    return [[[(k//4, c) for k, c in r.items() if k % 4 == i]
             for i in range(4)] for r in edge]


def opposite(w, j):
    """Vary position 2 on the degree j simplex, leaving position 0 formal."""
    rows = []
    for a, b, c in product(range(j+1), repeat=3):
        if a+b+c > j:
            continue
        x = (1, a, b, c)
        matrix = [[[] for _ in range(4)] for _ in range(4)]
        for i, u, v in product(range(4), repeat=3):
            coeff = sum(w[4*i+u, 4*k+v]*x[k] for k in range(4))
            if coeff:
                matrix[u][v].append((i, fmpq(int(coeff.p), int(coeff.q))))
        rows.extend(coefficient_rows(matrix, j))
    return rows


def rank(rows):
    return fmpq_mat(rows).rank() if rows else 0


def pure_free(edge):
    # The 2 by 2 minors of a general relation give all 21 quadrics in six variables.
    pairs = list(combinations(range(4), 2))

    def minor(x, y, a, b, c, d):
        return (x.get(4*a+c, 0)*y.get(4*b+d, 0) - x.get(4*a+d, 0)*y.get(4*b+c, 0))

    rows = [[minor(x, y, a, b, c, d)+minor(y, x, a, b, c, d)
             for (a, b), (c, d) in product(pairs, repeat=2)]
            for i, x in enumerate(edge) for y in edge[i:]]
    assert rank(rows) == 21


def bad_site(edge):
    """Measure the two parts of the maximal-minor scheme on the boundary."""
    u, v, t = sp.symbols("u v t")
    minors = maximal_minors(edge)

    def equations(x):
        return [sum(sp.Rational(int(c.numerator), int(c.denominator))
                    * sp.prod(x[i] for i in m) for m, c in q.items()) for q in minors]

    def length(ideal):
        basis = sp.groebner(ideal, u, v, t, order="grevlex", domain=sp.QQ)
        assert basis.is_zero_dimensional
        lm = [g.LM(order=basis.order).exponents for g in basis.polys]
        bounds = [min(m[i] for m in lm if m[i] == sum(m)) for i in range(3)]
        return sum(not any(all(i >= j for i, j in zip(word, m)) for m in lm)
                   for word in product(*map(range, bounds)))

    p = (-sp.Rational(1, 2), 0, 0, 1)
    assert sp.Matrix(6, 4, lambda i, j: sum(
        p[k]*sp.Rational(str(edge[i].get(4*k+j, 0))) for k in range(4))).rank() == 2
    assert length(equations((1-t/2, u, v, t))) == 15
    for x in [(-t/2, 1, v, t), (-t/2, 0, 1, t)]:
        assert list(sp.groebner(equations(x), v, t, domain=sp.QQ)) == [1]
    local = equations((u+p[0], v, t, 1))
    lengths = [length(local + [u**i*v**j*t**(n-i-j)
                              for i in range(n+1) for j in range(n-i+1)])
               for n in range(1, 5)]
    assert lengths == [1, 4, 5, 5]
    print("Maximal minors: length 15 away from the rank-two site, local lengths", lengths)


def inspect(w, all_orders=False):
    rotations, edges = [], []
    for _ in range(4):
        rotations.append(w)
        assert w.rank() == 6
        edges.append([sparse(r) for r in w.columnspace()])
        entries = list(w)
        w = sp.Matrix(16, 16, [entries[64*(i % 4)+i//4] for i in range(256)])
    finite = list(map(finite_edge_by_minors, edges))
    if finite == [False, True, True, False]:
        pure_free(edges[1])
        pure_free(edges[2])
    forward = [evaluation_cubics(r).rank() for r in edges]
    backward = [evaluation_cubics(reversal(edges[i-1])).rank() for i in range(4)]
    left = [minor_cokernel(maximal_minors(r), 4) == 20 for r in edges]
    right = [minor_cokernel(maximal_minors(reversal(edges[i-1])), 4) == 20 for i in range(4)]
    sizes = []
    for i, w in enumerate(rotations):
        h = (i+2) % 4
        assert finite_window(edges[i:]+edges[:i]) == all(finite)
        if finite[i]:
            assert (forward[h] == backward[(h+1) % 4] == 20) == all(finite)
            if finite[(i+1) % 4]:
                assert (backward[i-1] == 20) == (forward[i-1] == 20) == all(finite)
        for j in range(1 if all_orders else 4, 5):
            a = coefficient_rows(evaluated(edges[i]), j)
            b = coefficient_rows(evaluated(reversal(edges[i-1])), j)
            common = opposite(w, j)
            r = rank(common)
            assert rank(a+common) == rank(a)
            assert rank(b+common) == rank(b)
            if left[h]:
                assert rank(a) == r
            if right[h]:
                assert rank(b) == r
            if j == 4:
                assert (r == 15) == (left[i] and left[h]) == (right[i] and right[h])
                sizes.append(r)
    assert sizes[:2] == sizes[2:]
    return finite, forward, backward, sizes[:2]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    raw = normal_form_tensor(*family(1))
    sample = sp.Matrix(16, 16, [raw.get(i, 0) for i in range(256)])
    answer = inspect(sample, True)
    print("Boundary:", answer)
    assert answer == ([False, True, True, False], [19, 20, 20, 20],
                      [19, 20, 20, 20], [15, 14])
    bad_site([sparse(r) for r in sample.columnspace()])
    assert inspect(symmetric_sample(), True) == ([True]*4, [20]*4, [20]*4, [15, 15])
    assert inspect(skew([[1]*4 for _ in range(4)])) == ([False]*4, [20]*4, [20]*4, [0, 0])
    assert not any(inspect(singular_extension())[0])
    print("PASS: evaluation minors, coefficient spaces and all starting positions over QQ")
