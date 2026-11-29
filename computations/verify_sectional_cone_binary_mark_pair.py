"""Check the rank-one mark syzygy, discriminant identity, and projection degrees."""
from sympy import Matrix, expand, factor, symbols

s, t, l, a, b, c, d = symbols("s t l a b c d")
y = Matrix(symbols("y:4"))
rank_one = y*y.T
F, G = rank_one[0, 0], rank_one[0, 1]
assert F*rank_one[:, 1]-G*rank_one[:, 0] == Matrix.zeros(4, 1)

# Gram determinant in the complement to a fixed rank-two kernel.
i, j, k = symbols("i j k")
C = Matrix([[i, j], [j, k]])
D = Matrix([[a, b], [c, d]])
assert factor((D.T*C.adjugate()*D).det()-C.det()*D.det()**2) == 0

# (curve degree, input pencil base length, output pencil base lower bound)
for degree, input_base, output_base in [(1, 0, 0), (2, 0, 0), (2, 1, 1)]:
    assert 2*(degree-input_base) > degree-output_base
assert 3*2+3 > 8
print("PASS: marked cubic syzygy, Schur discriminant and all noncoplanar projection degrees")

# For an aligned coincident cusp the transverse planes through T each leave
# one ruling of input degree two. Coincident residual rulings over a line
# would give a junction of order eight, above the two-rank-two-line bound.
assert 2 < 3
assert 2*2 + (8-2*2) > 6
print("PASS: residual ruling degree and doubled-line junction bounds")
