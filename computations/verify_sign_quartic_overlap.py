"""An obstructed deformation of the four-vertex anticommutative algebra.

2026-12-28 v1. Run with Python 3 and SymPy, without -O. This checks one
direction independently of the four-tensor slice and its branch count.
See research/notes/deformation-strategy.md for the interpretation.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product

import sympy as sp


LETTERS = range(4)
PAIRS = list(combinations(LETTERS, 2))
TRIPLES = list(combinations(LETTERS, 3))
NORMAL = list(combinations_with_replacement(LETTERS, 3))
# The coordinate (slot, (i,j), (k,l)) adds a multiple of kl to the
# right side of the rule ji -> -ij for the first or second adjacent pair.
KEYS = list(product(range(2), PAIRS, combinations_with_replacement(LETTERS, 2)))
INDEX = {key: i for i, key in enumerate(KEYS)}


def vector(data):
    result = sp.zeros(len(KEYS), 1)
    for key, value in data.items():
        result[INDEX[key]] = value
    return result


def overlap(lifts, degree):
    """Coefficient of t^degree in left-first minus right-first reduction."""
    changes = defaultdict(list)
    for power, column in enumerate(lifts, 1):
        for (index, _), coeff in column.todok().items():
            slot, pair, output = KEYS[index]
            changes[slot, pair].append((output, power, coeff))

    @lru_cache(None)
    def reduce_word(word, n, slot=None):
        if slot is None:
            if word[0] > word[1]:
                slot = 0
            elif word[1] > word[2]:
                slot = 1
            else:
                return {word: 1} if n == 0 else {}
        pair = word[slot:slot+2][::-1]
        result = defaultdict(int)
        # Each recursion lowers n or, at constant n, the inversion count.
        for output, power, coeff in [(pair, 0, -1)] + changes[slot, pair]:
            if power > n:
                continue
            target = word[:slot] + output + word[slot+2:]
            for normal, value in reduce_word(target, n-power).items():
                result[normal] += coeff * value
        return result

    values = []
    for triple in TRIPLES:
        left, right = [reduce_word(triple[::-1], degree, i) for i in range(2)]
        values.extend(left.get(w, 0) - right.get(w, 0) for w in NORMAL)
    return sp.Matrix(values).applyfunc(sp.expand)


def basis_change(slot, a, b):
    """Infinitesimal replacement of a by a + epsilon b in one arrow space."""
    data = defaultdict(int)
    for side in range(2):
        pos = slot - side
        if pos not in (0, 1):
            continue
        for pair in PAIRS:
            for word in (pair, pair[::-1]):
                if word[pos] == a:
                    out = word[:pos] + (b,) + word[pos+1:]
                    data[side, pair, tuple(sorted(out))] += 1 if out[0] <= out[1] else -1
    return vector(data)


def check():
    linear = sp.Matrix.hstack(*(overlap([v], 1) for v in sp.eye(120).columnspace()))
    rows, cols = list(linear.T.rref()[1]), list(linear.rref()[1])
    inverse = linear.extract(rows, cols).inv()
    cok = sp.Matrix.hstack(*linear.T.nullspace()).T

    def solve(residual):
        result = sp.zeros(120, 1)
        for j, coeff in zip(cols, -inverse * residual[rows, :]):
            result[j] = sp.expand(coeff)
        assert (linear * result + residual).applyfunc(sp.expand).is_zero_matrix
        return result

    def direction(pair, out):
        sign = 1 if pair == out or out[0] == out[1] else -1
        return vector({(0, pair, out): 1, (1, pair, out): sign})

    gauge = sp.Matrix.hstack(*(basis_change(i, a, b)
                              for i, a, b in product(range(3), LETTERS, LETTERS)))
    tangent = [direction(pair, pair) for pair in PAIRS if 0 not in pair]
    tangent += [direction(pair, out) for pair in PAIRS
                for out in combinations_with_replacement(sorted(set(LETTERS)-set(pair)), 2)]
    frame = sp.Matrix.hstack(*tangent)
    full = gauge.row_join(frame)
    assert len(cols) == 57 and gauge.rank() == 42
    assert (linear * full).is_zero_matrix and full.rank() == 63

    x = (direction((1, 2), (1, 2)) - direction((1, 3), (1, 3))
         - direction((2, 3), (2, 3)) + direction((0, 1), (2, 2))
         + direction((2, 3), (0, 1)))
    y = solve(overlap([x], 2))

    def quadratic(v):
        return cok * overlap([v], 2)

    assert quadratic(x).is_zero_matrix
    jac = sp.Matrix.hstack(*(quadratic(x+h) - quadratic(h) for h in tangent))
    pivots, eqs = list(jac.rref()[1]), list(jac.T.rref()[1])
    assert len(pivots) == 15
    cubic = cok * overlap([x, y], 3)
    y -= frame[:, pivots] * jac.extract(eqs, pivots).inv() * cubic[eqs, :]
    # All possible y compatible with order three, modulo basis changes at t^2.
    y += frame * sp.Matrix.hstack(*jac.nullspace()) * sp.Matrix(sp.symbols("a:6"))
    z = solve(overlap([x, y], 3)) + frame * sp.Matrix(sp.symbols("b:21"))
    witness = TRIPLES.index((0, 1, 3)) * len(NORMAL) + NORMAL.index((2, 2, 2))
    assert linear[witness, :].is_zero_matrix
    assert overlap([x, y, z], 4)[witness] == -1
    print("PASS: ranks 57, 42, 15. For all lifts through t^3, 310 -> 222 at t^4 is -1.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check()
