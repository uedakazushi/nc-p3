"""Check the universal leading determinant and the graph identity without division."""

from itertools import permutations
from sympy import Matrix, expand, symbols

# Order of each entry along the input axis in vertex, direction, complement order.
orders = [[2, 2, 1, 1], [2, 1, 1, 1], [1, 1, 0, 0], [1, 1, 0, 0]]
terms = [(perm, sum(orders[i][j] for i, j in enumerate(perm)))
         for perm in permutations(range(4))]
assert min(order for perm, order in terms) == 3
assert all(perm[1] == 1 for perm, order in terms if order == 3)
f, b, c, l, m, n, u, v = symbols("f b c l m n u v")
D = Matrix([[l, m], [m, n]])
B = Matrix([b, c])
form = D.det()*f - (B.T*D.adjugate()*B)[0]
assert expand(Matrix([[f, b, c], [b, l, m], [c, m, n]]).det()-form) == 0
W = Matrix([u, v])
jet = -D*W
subs = {b: jet[0], c: jet[1], f: -(jet.T*W)[0]}
assert expand(form.subs(subs, simultaneous=True)) == 0
assert [d for d in (4, 5, 6) if (17 <= 15 if d == 4 else 4+d <= 8)] == []
print("Verified all determinant term orders and the universal transverse identity")
