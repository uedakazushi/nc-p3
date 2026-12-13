"""Constant obstruction after normalizing an invertible edge. Singular over F_101."""

from itertools import product
import os
import subprocess
import sympy as s
import numpy as np
from flint import nmod_mat
from verify_double_site_invertible import blocks
from verify_double_site_odd_matrix import system


def coefficients():
    _, E, (A, B, C, D, P, R) = blocks()
    M = P * R - (A * C - C * A)
    L = [s.eye(2), P, M, R.T]
    T = [A.T, B.T, C, D]
    variables = [*A[:3], *B[:3], *C[:3], *D[:3], *P, *R]
    _, V, K, q, v = system(L, T, check_base=False)
    V = V.subs(dict.fromkeys(q, 0))
    rows = []
    for idx in product(range(2), repeat=4):
        sub = {v[2 * i + j]: int(idx[i] == j) for i, j in product(range(4), range(2))}
        row = [g.xreplace(sub).expand() for g in [K, V]]
        for g, d in zip(row, [2, 3]):
            f = s.Poly(g, *variables, domain=s.ZZ)
            assert f.is_zero or (f.is_homogeneous and f.total_degree() == d)
        rows.append(row)
    return variables, E[:3], s.Matrix(rows)


def section(data):
    n = 9
    variables, E, V = data
    rng = np.random.Generator(np.random.PCG64(4821))
    W = rng.integers(0, 101, (20, n), dtype=np.int64)
    assert nmod_mat(W.tolist(), 101).rank() == n
    x = ["x" + str(i) for i in range(n)]
    z = s.symbols("z0:20")

    def expression(g):
        return str(g.xreplace(dict(zip(variables, z)))).replace("**", "^")

    lines = ["ring r=101,(" + ",".join(x) + "),dp;"]
    for i, row in enumerate(W):
        lines.append(
            "poly z%d=" % i + "+".join(str(a) + "*" + b for a, b in zip(row, x)) + ";"
        )
    lines += [
        "ideal e=" + ",".join(map(expression, E)) + ";",
        "matrix V[16][2]=" + ",".join(map(expression, V)) + ";",
        "ideal I=e,minor(V,2);ideal J=std(I);",
        'print("DIM "+string(dim(J)));print("DEG "+string(mult(J)));quit;',
    ]
    run = subprocess.run(
        [os.environ.get("SINGULAR_BIN", "Singular"), "-q"],
        input="\n".join(lines) + "\n",
        text=True,
        capture_output=True,
        check=True,
    )
    log = run.stdout + run.stderr
    print(log)
    assert "?" not in log and "DIM 1" in log and "DEG 108" in log


if __name__ == "__main__":
    section(coefficients())
