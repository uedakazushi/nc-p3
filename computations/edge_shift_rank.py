"""Exact four-step identity on AS point schemes, see edge_saturation.tex.

Use the same rational tensor JSON as finite_rank_recognition.py.
In the result code W-or-B, W denotes Q_30 and B denotes O_8.
"""
import argparse
import json
from itertools import product
from pathlib import Path

from finite_rank_recognition import (I, ONE, evaluation_cubics, fmpq_mat,
                                     maximal_minors, monomials, recognize,
                                     reduction, sparse, sp)


def four_edges(w):
    edges = []
    for _ in I:
        basis = sp.Matrix.hstack(*w.columnspace()).T.rref()[0]
        edges.append([sparse(row) for row in basis.tolist()])
        w = sp.Matrix(16, 16, [w[64*(i % 4)+i//4] for i in range(256)])
    return edges


def quotient(edge, a=4, b=3):
    indices = {m: i for i, m in enumerate(product(monomials(a), monomials(b)))}

    def multiples():
        for x, y, r in product(monomials(a-1), monomials(b-1), edge):
            yield {indices[tuple(sorted(x+(k//4,))), tuple(sorted(y+(k % 4,)))]: c
                   for k, c in r.items()}
    free, proj = reduction(multiples(), len(indices))
    return indices, free, proj


def cofactors(edge, reverse):
    cubics = evaluation_cubics(edge, transpose=reverse)
    # Triples of columns are listed by omitted index 3,2,1,0.
    return [fmpq_mat([[(-1)**j*cubics[4*r+3-j, c] for c in range(20)]
                      for r in range(20)]) for j in I]


def identity(edges):
    """Input edges in order 01,12,23,30 in a standard AS frame."""
    indices, free, proj = quotient(edges[1])
    left = cofactors(edges[0], True)
    right = cofactors(edges[2], False)
    cubic = monomials(3)
    for i in I:
        tests = [fmpq_mat(20, 20) for _ in free]
        for j, x in enumerate(cubic):
            for k, y in enumerate(cubic):
                for r, value in proj[indices[tuple(sorted(x+(i,))), y]].items():
                    tests[r][j, k] = value
        for test in tests:
            evaluated = [m*test for m in left]
            for relation in edges[3]:
                value = fmpq_mat(20, 20)
                for key, coeff in relation.items():
                    b, a = divmod(key, 4)
                    value += (evaluated[a]*right[b].transpose())*coeff
                if value:
                    return False
    return True


def classify(w):
    passed = recognize(w, as_only=True)
    if passed is not True:
        return "outside-X" if passed == "outside-X" else "non-AS"
    edges = four_edges(w)
    if not any(maximal_minors(edges[1])):
        return "polynomial"
    return "W-or-B" if identity(edges) else "other-AS"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    data = json.loads(parser.parse_args().file.read_text())
    if not isinstance(data, list) or len(data) != 256 or not all(type(x) in (int, str) for x in data):
        parser.error("Expected 256 integers or rational strings")
    print(json.dumps(classify(sp.Matrix(16, 16, [sp.Rational(x) for x in data]))))
