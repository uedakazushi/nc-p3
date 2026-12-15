"""Exact tests of the one-edge criterion including nonreduced supports."""
from itertools import product

import sympy as sp
from flint import fmpq_mat

from finite_edge_stability import classify, point_test, supports
from finite_rank_recognition import I, sparse
from verify_double_middle_closed_gates import double_middle_display
from verify_finite_rank_recognition import binary_sample, change, walsh_sample
from verify_simple_weight_torus import B, C, monomial_chart, solve_chart


def check_quadratic_field():
    # Regular representation of Q[t]/((t^2-2)^10), not claimed to be a window.
    t = sp.Symbol("t")
    matrix = fmpq_mat(20, 20)
    f = sp.Poly((t**2-2)**10, t)
    for j in range(20):
        if j:
            matrix[j, j-1] = 1
        matrix[j, 19] = -int(f.nth(j))
    identity = fmpq_mat(20, 20)
    for j in range(20):
        identity[j, j] = 1
    data, = supports([identity, matrix, matrix*matrix, matrix*matrix*matrix])
    degree, length, field, (a, b, c, d) = data
    assert (degree, length) == (2, 10)
    assert a == field.one and b*b == c == 2*a and d == b*c
    return field


def main():
    field = check_quadratic_field()
    # Local test only. Three diagonal eliminations and three squares.
    rel = []
    for i in (1, 2, 3):
        m = sp.zeros(4)
        m[0, i], m[i, 0] = 1, -1
        rel.append(sparse(m))
        n = sp.zeros(4)
        n[i, i] = 1
        rel.append(sparse(n))
    p = [field.one, field.zero, field.zero, field.zero]
    assert point_test(rel, field, p)["direction"] == "0111"
    assert classify(sp.zeros(16)) == {"not_four_finite": "outside-X"}
    for w in (walsh_sample(), binary_sample(False)):
        result = classify(w)
        assert result["stable"] and sum(z["degree"] for z in result["orbits"]) == 20
    double = double_middle_display("diagonal", sp.Integer(2), sp.Rational(1, 2), sp.eye(2))
    first, second = solve_chart(monomial_chart()[0])
    for data, direction, n in [(double, "0112", 9), (first, "0123", 10), (second, "0123", 10)]:
        w = sp.Matrix(16, 16, [sp.sympify(data.get(word, 0)).subs({B: 3, C: 5})
                                for word in product(I, repeat=4)])
        result = classify(change(w))
        assert not result["stable"]
        assert sum(z["degree"]*z["length"] for z in result["orbits"]) == 20
        assert [z["length"] for z in result["orbits"] if z["direction"] == direction] == [n, n]
        edge = [sparse(v) for v in w.columnspace()]
        assert point_test(edge, field, p)["direction"] == direction
    print("PASS: two stable inputs, three nonstable torus windows, quadratic field and spatial local tests")


if __name__ == "__main__":
    main()
