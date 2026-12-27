"""Test P_7 (seven points in the plane) and Bi_7 (bielliptic septic) on an AS edge over QQ.

The input must already be certified. JSON predicates use keys S(2,3) and C65 respectively.
"""
import argparse
from itertools import product
import json
from pathlib import Path

import sympy as sp


def analyze(rows):
    if rows.shape != (6, 16) or rows.rank() != 6 or not all(x.is_Rational for x in rows):
        raise ValueError("expected six independent rational rows of length 16")
    rel = [rows.row(i).reshape(4, 4) for i in range(6)]
    symbols = range(4)
    mu = sp.Matrix([[sum(r[u, k] for u in symbols if sorted((i, u)) == [a, b])
                     for i in symbols for r in rel]
                    for a, b, k in product(symbols, repeat=3) if a <= b])
    ker = mu.nullspace()
    n = len(ker)

    def result(d=False, c=False):
        return {"linear_syzygies": n, "S(2,3)": d, "C65": c}

    if n in (0, 4):
        return result(n == 4)
    if n not in (1, 2):
        raise ValueError("invalid AS syzygy dimension")
    triples = []
    points = []
    for v in ker:
        m = v.reshape(4, 6)
        p, = m.T.nullspace()
        points.append(p)
        triples.extend(row.reshape(4, 4) for row in (m*rows).rowspace())
    if n == 1:
        p = points[0]
        q, = sp.Matrix.vstack(*triples).nullspace()
        if any((p.T*r*q)[0] for r in rel):
            return result(c=True)
        left = sp.Matrix.hstack(*(r*q for r in rel))
        right = sp.Matrix.hstack(*(r.T*p for r in rel))
        _, pivots = left.rref()
        extension = sp.Matrix.hstack(left[:, pivots], sp.eye(4)[:, next(i for i in symbols if p[i])])
        transfer = right[:, pivots].row_join(sp.zeros(4, 1))*extension.inv()
        return result(all((transfer*r + r.T*transfer.T).is_zero_matrix for r in triples))
    # The two independent triples span five skew forms in a common frame.
    def constraints(h):
        return sp.Matrix.vstack(*[(r*h.T+h*r.T).reshape(16, 1) for r in triples])
    system = sp.Matrix.hstack(*(constraints(sp.eye(16)[:, i].reshape(4, 4)) for i in range(16)))
    sol, = system.nullspace()
    g = sol.reshape(4, 4)
    if not g.det():
        raise ValueError("common skew frame is singular")
    plane = sp.Matrix.hstack(*points)
    rank = sp.Matrix.vstack(*[(r*g.T+g*r.T)*plane for r in rel]).rank()
    return result(rank < 2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    data = json.loads(parser.parse_args().file.read_text())["rows"]
    if any(type(x) not in (str, int) for row in data for x in row):
        parser.error("use integer or rational string entries")
    print(json.dumps(analyze(sp.Matrix([[sp.Rational(x) for x in row] for row in data]))))
