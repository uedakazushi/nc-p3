"""Quadratic obstructions at (-1,1,1,-1), exactly over QQ[a]/(a^4+1)."""
from collections import defaultdict
from itertools import combinations_with_replacement, product

import sympy as sp

from verify_ore_resonant_double_pair import (
    A_ROOT, EXTRA, PAIRS, PIVOT, WORDS, ExactCut, background, common_lie,
    exact_matrix, field_expression, field_scalar, flatten, linear_block,
    orbit_columns, resonant_background, resonant_corrections, weight,
)


def adjoint(v):
    middle = common_lie(v, 0, 3)
    return [v, middle, common_lie(middle, 0, 3)]


def check():
    base = resonant_background()
    p, q, *rest = resonant_corrections()
    deriv = {w: field_expression(field_scalar(v.diff(A_ROOT)))
             for w, v in background(A_ROOT).items()}
    vectors = adjoint(p) + adjoint(q) + [deriv] + rest
    names = sp.symbols('p0 p1 p2 q0 q1 q2 h A B C X Y Z')
    weights = []
    for v in vectors:
        char, = {weight(w) for w in v}
        weights.append(char)
    cuts = [ExactCut(base, i) for i in range(2)]
    words = defaultdict(list)
    for w in WORDS:
        words[weight(w)].append(w)
    pairs = list(combinations_with_replacement(range(13), 2))
    columns = defaultdict(list)
    for e in cuts:
        mats = [flatten(v, e.side) for v in vectors]
        left = [e.left * m[:, PIVOT] * e.inverse for m in mats]
        right = [m[PIVOT, :] * e.right for m in mats]
        for i, j in pairs:
            v = left[i] * right[j]
            if i != j:
                v += left[j] * right[i]
            columns[i, j].append(v)

    equations = set()
    rank = orbit = rows = 0
    targets = {weight(PAIRS[u]+PAIRS[v]) for u, v in product(EXTRA, repeat=2)}
    for char in sorted(targets | set(words)):
        block = words[char]
        keys, linear = linear_block(cuts, block, char)
        rows += len(keys)
        rank += linear.rank()
        if block:
            group = orbit_columns(base, block)
            orbit += group.shape[1]
            vs = [v for v, wt in zip(vectors, weights) if wt == char]
            if vs:
                mat = exact_matrix(sp.Matrix([[v.get(w, 0) for v in vs] for w in block]))
                assert not linear.matmul(mat).to_sparse().nnz()
                assert group.hstack(mat).rank() == group.shape[1] + len(vs)
        indices = [(i, j) for i, j in pairs
                   if tuple(x+y for x, y in zip(weights[i], weights[j])) == char]
        if not indices or not keys:
            continue
        second = exact_matrix(sp.Matrix([[columns[k][s][u, v] for k in indices]
                                         for s, u, v in keys]))
        echelon, _ = linear.hstack(second).rref()
        for row in echelon.to_list()[linear.rank():echelon.rank()]:
            equations.add(sum(names[i]*names[j]*field_expression(z)
                              for (i, j), z in zip(indices, row[linear.shape[1]:])))
    assert (rows, rank, orbit) == (200, 187, 56)
    p0, p1, p2, q0, q1, q2, h, A, B, C, X, Y, Z = names
    assert equations == {
        p0*q1-p1*q0, p0*q2-p2*q0, p1*q2-p2*q1,
        h*X, h*Y, h*Z, q2*A, q1*A+q2*B, q0*A+2*q1*B+2*q2*C,
        q0*B+2*q1*C, q0*C,
    }
    print("PASS: QQ[a]/(a^4+1), 200 rows, ranks 187 and 56, 13 directions,"
          " 91 monomials, 11 obstruction equations.")


if __name__ == '__main__':
    check()
