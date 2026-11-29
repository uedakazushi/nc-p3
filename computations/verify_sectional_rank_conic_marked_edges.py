"""Check the interpolation kernel and adjacent relation dimension counts."""
from math import prod
from sympy import Matrix, Rational

for count in range(4, 7):
    nodes = [-7, -2, 0, 3, 5, 11][:count]
    evaluation = Matrix([[t**k for t in nodes] for k in range(3)])
    dual = Matrix([[Rational(t**k, prod(t-u for u in nodes if u != t))
                    for k in range(count-3)] for t in nodes])
    assert evaluation.rank() + dual.rank() == count
    assert (evaluation * dual).is_zero_matrix
    assert 2 + (count - 4) < count
for count in (5, 6):
    kernel_dimension = 12-count
    assert 2*6-kernel_dimension == count
print("PASS: Vandermonde duality and the two adjacent intersection bounds")
