"""Verify the lower-degree interpolation kernel and the symmetric lift identity."""
from math import prod
from sympy import Matrix, Rational, expand, symbols

for count in range(3, 7):
    nodes = [-9, -4, 0, 2, 6, 13][:count]
    evaluation = Matrix([[t**k for t in nodes] for k in range(2)])
    dual = Matrix([[Rational(t**k, prod(t-u for u in nodes if u != t))
                    for k in range(count-2)] for t in nodes])
    assert evaluation.rank() + dual.rank() == count
    assert (evaluation * dual).is_zero_matrix
    assert 2 + (count - 3) == count - 1

L = Matrix(2, 2, symbols("a b c d"))
K = Matrix(2, 2, symbols("u v w y"))
def skew(M):
    return expand(M[0, 1] - M[1, 0])

assert skew(L.T * K) == skew(K * L.adjugate())
x0, x1, x2 = symbols("x0 x1 x2")
X = Matrix([[x0, x1], [x1, x2]])
assert skew(L.T * X * L) == 0
print("PASS: lower interpolation ranks and alternating middle quadratic identity")
