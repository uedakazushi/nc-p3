"""Linear slice tests for vertex reflections with python-flint and Singular.

The first normal form has same-sign columns.  For the mixed sign case
the second column is already a solution, so remove a coordinate.
"""

import itertools as it
import random, subprocess, os
from flint import nmod_mat as mat, fmpz_mat

p = 1009
V = range(4)


def pencil(blocks, eigs):
    K = []
    start = 0
    for size in blocks:
        for j in range(size):
            K.append([int(i == start + j or i == 5 + start + j) for i in range(8)])
        start += size + 1
    for lam, size in eigs:
        for j in range(size):
            K.append(
                [
                    int(i == start + j)
                    + lam * int(i == start + j + 4)
                    + int(j > 0 and i == start + j + 3)
                    for i in range(8)
                ]
            )
        start += size
    assert start == 4
    Q, h = mat(K, p).nullspace()
    assert h == 8 - len(K)
    N = [
        [int(x) if int(x) < p // 2 else int(x) - p for x in row]
        for row in Q.transpose().tolist()[:h]
    ] + [[0] * 8] * (6 - h)
    assert (
        fmpz_mat(N).rank() == h and (fmpz_mat(N) * fmpz_mat(K).transpose()).rank() == 0
    )
    return N


def equations(N, sig):
    data = []
    for z, s in enumerate(sig):
        for i, j in (
            it.combinations(V, 2) if s == 1 else it.combinations_with_replacement(V, 2)
        ):
            data.append(
                [
                    int(l == j) * int(N[k][4 * z + i])
                    - s * int(l == i) * int(N[k][4 * z + j])
                    for k in range(6)
                    for l in V
                ]
            )
    return data


def model(N, t):
    M, h = mat(equations(N, t), p).nullspace()
    assert fmpz_mat(equations(N, t)).rank() == 24 - h
    return mat(M.transpose().tolist()[:h], p)


def trial(blocks, eigs, mixed=0):
    sig = [-1, 1] if mixed else [1, 1]
    xs = [mixed] * 3 + [-mixed] if mixed else [1, 1, -1, -1]
    r = 2 if mixed else 4
    seed = 0
    rng = random.Random(seed)
    N = pencil(blocks, eigs)
    models = [model(N, [s * t for t in sig]) for s in xs]
    m = sum(blocks) + sum(size for _, size in eigs)
    e = sum(size for _, size in eigs)
    dims = [a.nrows() for a in models]
    if mixed:
        assert dims == [8 + int(s == 1) * e for s in xs]
    else:
        assert dims == [12, 12, 4 + e, 4 + e]

    rows = []
    for _ in range(r):
        ms = [
            (
                mat(1, m.nrows(), [rng.randrange(p) for i in range(m.nrows())], p) * m
            ).tolist()[0]
            for m in models
        ]
        stack = [[int(u[4 * k + i]) for u in ms for i in V] for k in range(6)]
        if mixed:
            skip = next(i for i in range(24) if N[i // 4][4 + i % 4])
            rows.append([v[:skip] + v[skip + 1 :] for v in equations(stack, xs)])
        else:
            rows.append(equations(stack, [-s for s in xs]))
    width = 23 if mixed else 24
    assert mat(rows[0], p).rank() == width
    code = f"ring R={p},(" + ",".join("abcd"[:r]) + "),dp;"
    code += (
        "module M="
        + ",".join(
            "["
            + ",".join(
                "+".join(
                    str(rows[t][i][j] % p) + "*" + "abcdefgh"[t]
                    for t in range(r)
                    if rows[t][i][j] % p
                )
                or "0"
                for j in range(width)
            )
            + "]"
            for i in range(len(rows[0]))
        )
        + ';option(redSB);module G=std(M);print("DIM="+string(dim(G)));quit;'
    )
    result = subprocess.run(
        [os.environ.get("SINGULAR_BIN", "Singular"), "-q"],
        input=code,
        text=True,
        capture_output=True,
        check=True,
    )
    assert "?" not in result.stdout and result.stdout.splitlines()[-1].startswith(
        "DIM="
    )
    d = int(result.stdout.splitlines()[-1][4:])
    need = (2 if m == 2 else 0) if mixed else (4 if m == 2 else e + 1)
    print(blocks, eigs, mixed, dims, "slice dimension", d, "codimension >=", r - d)
    assert r - d >= need


if __name__ == "__main__":
    assert __debug__
    for blocks, eigs in [
        ([1, 1], []),
        ([0, 2], []),
        ([0, 1], [(1, 1)]),
        ([0, 0], [(1, 1), (2, 1)]),
        ([0, 0], [(1, 2)]),
        ([3], []),
        ([2], [(1, 1)]),
        ([1], [(1, 1), (2, 1)]),
        ([1], [(1, 2)]),
        ([0], [(1, 1), (2, 1), (3, 1)]),
        ([0], [(1, 1), (2, 2)]),
        ([0], [(1, 3)]),
    ]:
        trial(blocks, eigs)
    for blocks, eigs in [
        ([1, 1], []),
        ([0, 2], []),
        ([0, 1], [(0, 1)]),
        ([3], []),
        ([2], [(0, 1)]),
    ]:
        for sign in (1, -1):
            trial(blocks, eigs, sign)
    print("PASS: twelve same-sign and ten mixed-sign slices")
