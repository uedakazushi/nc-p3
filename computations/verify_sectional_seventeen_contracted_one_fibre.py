"""Check the single-fibre input tree and all horizontal section degree profiles."""
from itertools import product
from sympy import Matrix, symbols

gram = Matrix.diag(-1, 0, -1, -1, -1, -1)
gram[0, 1] = gram[1, 0] = 1
T, f, e1, F, V, s = [Matrix.eye(6).col(i) for i in range(6)]


def pair(left, right):
    return left.dot(gram * right)


H = 2*T + 4*f-e1-F-V-s
E, D = f-e1-F, e1-V
tree = [F, E, D, V-s, s]
assert sum(tree, 0*f) == f
assert [pair(H, comp) for comp in tree] == [1, 0, 0, 0, 1]
assert all(pair(x, y) == int(j-i == 1)
           for i, x in enumerate(tree) for j, y in enumerate(tree) if i < j)
profiles = set()
for d, n1, n2, n3, ns in product((1, 2), *[(0, 1)]*4):
    if n1+n2 > 1 or not ns <= n3 <= n1:
        continue
    C = T+d*f-n1*e1-n2*F-n3*V-ns*s
    m = pair(H, C)
    if m > 3 or (m == 3 and not ns):
        continue
    profiles.add((d, m, n1, n2, n3, ns))
    assert pair(C, C) == m-3
assert profiles == {(1, 1, 1, 0, 1, 1), (1, 2, 1, 0, 1, 0),
                    (2, 3, 1, 0, 1, 1)}
conic = T+2*f-e1-V-s
assert pair(conic, T) == pair(conic, s) == 1
# A conic sharing the straight-line 2-jet vanishes along that whole line.
u, v = symbols("u v")
c = symbols("c0:6")
q = c[0]+c[1]*u+c[2]*u**2+c[3]*v+c[4]*u*v+c[5]*v**2
assert q.subs(v, 0).as_poly(u).all_coeffs() == [c[2], c[1], c[0]]
assert q.subs(dict.fromkeys(c[:3], 0)).expand().subs(v, 0) == 0
assert 20-3*3 > 10 and 20-2*3 > 16-3
print("Single fibre: tree, three section profiles, conic tangency and mark deficits PASS.")
