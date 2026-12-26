"""Hensel certificate for interpolation from the twenty thin characters."""

from itertools import combinations_with_replacement, product
from math import prod

import random
import numpy as np
import sympy as sp
from flint import nmod_mat, nmod_mpoly_ctx
import verify_thirty_central_nodes as chart
from verify_minimum_central_characters import modular_points, partner, rational_example

p = 2657
digits = 5
mod = p**digits
K = range(4)


def lift(point, rules):
    cols = [next(i for i in K if row[i] % p) for row in point]
    free = [(i, j) for i, j in product(K, repeat=2) if j != cols[i]]
    x = [
        [int(c) * pow(int(row[j]), -1, p) % p for c in row]
        for j, row in zip(cols, point)
    ]

    def values():
        return [
            sum(c * x[i][j] * x[(i + 1) % 4][k] for (j, k), c in rule.items()) % mod
            for i in K
            for rule, _ in rules[i]
        ]

    old = values()
    jac = []
    for i, j in free:
        x[i][j] += 1
        jac.append([(v - u) % p for v, u in zip(values(), old)])
        x[i][j] -= 1
    rows = chart.piv(nmod_mat(jac, p))
    assert len(rows) == 12
    solve = nmod_mat([[col[r] for col in jac] for r in rows], p).inv()
    for n in range(1, digits):
        err = values()
        assert not any(v % p**n for v in err)
        delta = solve * nmod_mat([[-(err[j] // p**n) % p] for j in rows], p)
        for (i, j), c in zip(free, delta.entries()):
            x[i][j] += p**n * int(c)
    assert not any(values())
    return x


def characters():
    chart.P, chart.DIGITS, chart.MOD = p, digits, mod
    rules, old = chart.lift_window()
    centers = chart.lift_centers(rules, old)
    w, _, reverse = rational_example()
    a = modular_points(w, p)
    b = partner(a, w, False, p)
    c = partner(b, reverse, True, p)
    d = partner(c, w.T, False, p)
    result = []
    for cycle in zip(a, b, c, d):
        x = lift(cycle, rules)
        row = [
            sum(
                int(v) * prod(x[i][j] for i, j in enumerate(word))
                for word, v in z[0].items()
            )
            % mod
            for z in centers
        ]
        assert any(v % p for v in row)
        result.append(row)
    assert len(result) == 20
    return result


def verify(*, residual=False):
    """Interpolate the thin points, optionally testing quadrics at residual nodes."""
    points = characters()
    for degree in [1, 2, 3, 4]:
        mons = list(combinations_with_replacement(range(5), degree))
        vals = [[prod(row[i] for i in word) % mod for word in mons] for row in points]
        counts = chart.lower_rank(np.array(vals, dtype=np.int64), digits)
        print(degree, counts)
        assert sum(counts) >= [5, 14, 20, 20][degree - 1]
    J = [
        [
            sum(
                prod(row[m] for l, m in enumerate(word) if l != j)
                for j, n in enumerate(word)
                if n == i
            )
            % mod
            for word in mons
        ]
        for row in points
        for i in range(5)
    ]
    counts = chart.lower_rank(np.array(J, dtype=np.int64), digits)
    print("gradients", counts, flush=True)
    assert sum(counts) == 68
    f = chart.central_form()
    variables = sp.symbols("a b c d z")
    ring = nmod_mpoly_ctx.get(tuple(map(str, variables)), mod)
    F = ring.from_dict({e: int(c) % mod for e, c in sp.Poly(f, *variables).terms()})
    L = sum((i + 1) * ring.gen(i) for i in range(5))

    def exps(n):
        return [
            tuple(word.count(i) for i in range(5))
            for word in combinations_with_replacement(range(5), n)
        ]

    m4 = exps(4)
    coeff = np.array([int(F.to_dict().get(e, 0)) for e in m4], dtype=object)
    assert not (np.array(J, dtype=object) @ coeff % mod).any()
    m7 = {e: i for i, e in enumerate(exps(7))}

    def mult(g):
        rows = np.zeros((70, 330), dtype=np.int64)
        for i, b in enumerate(m4):
            for e, c in g.to_dict().items():
                rows[i, m7[tuple(j + k for j, k in zip(e, b))]] = int(c)
        return rows

    M = np.vstack([mult(F.derivative(i)) for i in range(5)])
    counts = chart.lower_rank(M, digits)
    print("J7", counts, flush=True)
    assert sum(counts) == 300
    B = np.block(
        [
            [M, np.zeros((350, 100), dtype=np.int64)],
            [mult(L**3), np.array(J, dtype=np.int64).T],
        ]
    )
    counts = chart.lower_rank(B, digits)
    print("block", counts, flush=True)
    assert sum(counts) == 369

    # Ten simultaneous copies, each with its own gradient constraints.
    # One shared copy of S_7/J_7 measures all ten further evaluations.
    rng = random.Random(7091)
    forms = [L**3]
    for _ in range(9):
        if residual:
            forms.append(sum(rng.randrange(1, p) * ring.gen(j) for j in range(5)) ** 2 * L)
        else:
            forms.append(sum(rng.randrange(1, p) * ring.gen(j) for j in range(5)) ** 3)
    C = np.zeros((1050, 1330), dtype=np.int64)
    C[:350, :330] = M
    for i, pol in enumerate(forms):
        block = C[350 + 70 * i : 420 + 70 * i]
        block[:, :330] = mult(pol)
        block[:, 330 + 100 * i : 430 + 100 * i] = np.array(J, dtype=np.int64).T
    counts = chart.lower_rank(C, digits)
    print("ten simultaneous blocks", counts, flush=True)
    assert sum(counts) == 990
    if residual:
        assert counts == [706, 234, 26, 12, 12]


if __name__ == "__main__":
    verify()
