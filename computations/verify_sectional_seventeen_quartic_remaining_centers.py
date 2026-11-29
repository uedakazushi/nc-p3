"""Check the intersection budgets, the input-plane determinant and its last jet test."""
from itertools import product
from sympy import Matrix, expand, symbols, zeros

# Third pattern: a contracted direction line through q must also traverse b and a ray center.
input_orders = (2, 1, 1, 1, 1)
kernel_orders = (3, 1, 1, 1, 0)
for tail in product((0, 1), repeat=4):
    hits = (1, *tail)
    input_sum = sum(a*b for a, b in zip(input_orders, hits))
    kernel_sum = sum(a*b for a, b in zip(kernel_orders, hits))
    if input_sum == 4 and kernel_sum <= 4:
        assert hits[-1] and sum(hits[1:4]) == 1
# The only simple first neighbors of q lie on distinct rays when b lies away from q.
assert 2 + max(input_orders[1:4]) < 2*input_orders[0]

# On E, the last diagonal entry is zero and the last column is k*l*d.
a, b, c, e, f, g, k, l = symbols("a b c e f g k l")
d = Matrix(symbols("u v w"))
M = Matrix([[a,b,c], [b,e,f], [c,f,g]])
column = k*l*d
block = M.row_join(column).col_join(column.T.row_join(zeros(1,1)))
polar = (d.T*M.adjugate()*d)[0]
assert expand(block.det(method="berkowitz") + k**2*l**2*polar) == 0
w = Matrix(symbols("i j m"))
assert (w*w.T).adjugate() == zeros(3)

# Restriction of a quartic to B. Conditions at a double zero and three other distinct
# points are independent (confluent Vandermonde); choose the double zero as origin.
x, y, z = symbols("x y z")
rows = [[1,0,0,0,0], [0,1,0,0,0]] + [[v**i for i in range(5)] for v in (x,y,z)]
assert expand(Matrix(rows).det() - (x*y*z)**2*(y-x)*(z-x)*(z-y)) == 0
print("PASS: basepoint budgets, restricted determinant and five independent quartic conditions")
