"""Check residual lengths and classes in the nonramified degree-five exclusion."""
from itertools import product
from sympy import Matrix

# Flag length three, at least two per external triple line at proper intersection.
admissible = [(k, extra) for k, extra in product(range(3), repeat=2)
              if 3+2*k+20-3-3*k-extra <= 16 or 20-3-3*k-extra <= 9]
assert admissible == [(2, 2)]
gram = Matrix.diag(-1, 0, -1, -1, -1, -1)
gram[0, 1] = gram[1, 0] = 1
T, f, e1, e2, e3, s = [Matrix.eye(6).col(i) for i in range(6)]


def pair(left, right):
    return left.dot(gram*right)


E, D, F = f-e1-e2, e1-e2, e2
G, V = f-e3, e3-s
H = 2*T+4*f-e1-e2-e3-s
quad = T+2*f-e1-e3-s
connector = T+f-e1-e3
tangent = T+f-e3-s
assert [pair(H, C) for C in (quad, connector, tangent)] == [3, 2, 2]
assert [pair(quad, C) for C in (D, F, T, s)] == [1, 0, 1, 1]
assert [pair(connector, C) for C in (D, F, T, V)] == [1, 0, 0, 1]
assert [pair(tangent, C) for C in (E, F, T, s)] == [1, 0, 0, 1]
assert H-quad-connector == G+D+2*e3
# The complete plane cut in the tangent case contains E+e1, plus gamma exceptionals.
assert H-quad-tangent == E+e1+e3+s
print("Degree-five residual budget and all satellite pairs of moving sections verified.")
