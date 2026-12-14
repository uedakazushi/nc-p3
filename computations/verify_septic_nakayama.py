#!/usr/bin/env python3
"""Septic shifts: all supports and exact marked tensors at the three forced spectra."""

from collections import Counter
from itertools import combinations, product
import sympy as s
from verify_septic_twist_classes import DELTA, NAMES, WEIGHTS, smith, support_data
from verify_septic_bielliptic_forms import intersections, mixed_row

EX = s.Matrix([[-3, 1, 2], [1, -3, 2], [1, 1, -2], [1, 1, 2]])


def low(active):
    M = WEIGHTS[active, :].col_join(EX)
    K = smith(M)[1]
    rhs = [int(i == 7) for i in active]
    out = set()
    for a, b, c, d in product(range(2), repeat=4):
        if all(t % 2 == 0 for t in K * s.Matrix(rhs + [1 - a, 1 - b, c, 1 - d])):
            out.add(a + b + c + d)
    return tuple(sorted(out))


def supports():
    count = Counter()
    for mask in range(256):
        data = support_data(mask)
        if not data:
            continue
        active, _, _, has_x, paired, _ = data
        key = "".join(NAMES[j] for j in active)
        signs = low(active)
        assert bool(signs) == has_x
        count[signs] += 1
        if 4 in signs:
            assert key in ["fqd", "pge", "fqdl", "pgel"] and not paired
        if key in ["dtl", "fgdt", "fqdl"]:
            assert (
                not paired and signs == {"dtl": (1,), "fgdt": (3,), "fqdl": (4,)}[key]
            )
        if not has_x:
            assert 7 in active
    assert count == {(): 55, (1, 3): 40, (3,): 55, (3, 4): 2, (1,): 38, (4,): 2}
    print(count)


def witness(key, alpha, beta, gamma, swap, expected):
    # Unit coefficients, including degenerations, without numerical approximation.
    I = s.I
    values = tuple(int(x in key) for x in NAMES)
    assert DELTA(*values) != 0
    f, p, g, q, d, e, t, l = values
    r, b, h, x, y = variables = s.symbols("r s h x y")
    H = h * h + l * r * b
    eqs = [
        r * (x - y) - f * b * b - p * H,
        b * (x + y) - g * r * r - q * H,
        x * y - d * r * r - e * b * b - t * H,
    ]
    rel = []
    for i, j in combinations(range(3), 2):
        row = [0] * 16
        row[4 * i + j], row[4 * j + i] = 1, -1
        rel.append(row)
    rel.extend(mixed_row(eq, variables) for eq in eqs)
    back = [[row[4 * j + i] for i, j in product(range(4), repeat=2)] for row in rel]
    (top,) = intersections(intersections(rel, back, 2), intersections(back, rel, 2), 3)
    W = dict(zip(product(range(4), repeat=4), top))
    assert W[2, 2, 0, 1] and W[2, 2, 0, 1] == -W[2, 2, 1, 0]
    a, b, c = map(s.sympify, (alpha, beta, gamma))
    mats = []
    for j in range(4):
        M = (
            s.diag(1 / a, 1 / b, 1 / c, 1)
            * s.eye(4)[:, [1, 0, 2, 3] if swap else [0, 1, 2, 3]]
        )
        M = M * s.diag(1, -1, 1, (-1) ** j if swap else -1)
        if j == 3:
            M = s.diag(1, 1, -1, 1) * M
        mats.append(M)
    factor = (-1 if swap else 1) / (a * b * c**2)
    perm = [1, 0, 2, 3] if swap else list(range(4))
    for w, x in W.items():
        img = tuple(perm[i] for i in w)
        assert (
            s.expand(
                x * s.prod(mats[j][img[j], i] for j, i in enumerate(w))
                - factor * W[img[-1:] + img[:-1]]
            )
            == 0
        )
    nu = -mats[3] * mats[2] * mats[1] * mats[0] / factor
    assert nu.applyfunc(s.expand) == s.diag(*expected), (key, nu)
    print(key, "JS" if swap else "S", nu.diagonal())


if __name__ == "__main__":
    supports()
    witness("dtl", 1, -1, 1, False, [1, 1, -1, 1])
    witness("fgdt", 1, 1, 1, False, [-1, -1, 1, -1])
    witness("fqdl", -1, s.I, (1 + s.I) * s.sqrt(2) / 2, False, [-1] * 4)
    witness("pqtl", -1, -1, s.I, True, [-1, -1, 1, -1])
