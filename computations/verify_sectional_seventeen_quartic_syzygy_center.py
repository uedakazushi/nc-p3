"""Check tangent terms of the quartic determinant and the plane projection genus."""
from sympy import Matrix, Poly, symbols

t = symbols("t")
columns = [Matrix(symbols(f"{name}0:3")) for name in ("l","q","r","b")]
linear, q_linear, q_constant, other = columns
smooth = linear.row_join(q_constant).row_join(other).det()
assert Poly((t*linear).row_join(q_constant+t*q_linear).row_join(other).det(),t).nth(1).expand() == smooth.expand()
assert Poly((t*linear).row_join(t*q_linear).row_join(other).det(),t).nth(1) == 0
for m,d in ((2,4),(3,3)):
    assert d == 7-(m+1)
    assert 4-m*(m-1)//2 == (d-1)*(d-2)//2
assert 4-4*3//2 < 0
axis = Matrix(symbols("a0:3"))
direction = Matrix(symbols("d0:3"))
c, b = symbols("c b")
linear_image = c*direction+b*axis
assert (direction.row_join(linear_image).row_join(q_linear).det()
        - b*direction.row_join(axis).row_join(q_linear).det()).expand() == 0
print("PASS: quartic tangent determinants, triple-point factorization and plane genus budgets")
