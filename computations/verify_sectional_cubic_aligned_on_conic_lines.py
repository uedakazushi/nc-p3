"""Check scroll intersections and the directional conic for the isolated ruling line."""
from sympy import Matrix, symbols

def intersect(first, second):
    a, b = first
    c, d = second
    return -a*c + a*d + b*c

E, F, C, twice_L = (1,0), (0,1), (1,1), (2,4)
assert [intersect(twice_L, v) for v in (E,F,C)] == [2,2,4]
assert intersect(C,C) == intersect(C,F) == 1 and intersect(C,E) == 0
s, t, u, a, b = symbols("s t u a b")
# O=[1:0:0], u+=[0:1:0], u-=[0:0:1]; their joining line is s=0.
factor = (a*t+b*u)*s
assert all(factor.subs(dict(zip((s,t,u), point))) == 0 for point in Matrix.eye(3).tolist())
print("PASS: horizontal intersection bounds and the two prescribed direction points")

# Two split anticanonical cubics have a double intersection in the prescribed
# conductor direction at p+, three other simple base points and four more points.
from collections import Counter
from itertools import product

def through(p, q):
    return Matrix([*p, 1]).cross(Matrix([*q, 1]))

def normalize(vector):
    return tuple(vector/next(value for value in vector if value != 0))

plus, e, z, minus = (0,0), (1,0), (2,0), (0,1)
cubics = ([through(plus, minus), through(e,(2,2)), through(z,(1,3))],
          [through(plus, z), through(plus,(3,2)), through(minus,(4,2))])
counts = Counter(normalize(l.cross(m)) for l, m in product(*cubics))
for point, length in [(plus,2), (minus,1), (e,1), (z,1)]:
    assert counts.pop(normalize(Matrix([*point,1]))) == length
assert list(counts.values()) == [1]*4
print("PASS: the aligned cubic pencil has four residual transverse points")

# At z a transverse crossing and a doubled exceptional both have order two.
u, v, a, b = symbols("u v a b")
for local in (u*v, u**2):
    assert local.subs({u: a*t, v: b*t}).expand().as_powers_dict()[t] == 2
assert (2-1)+(2-1) < 3 < 1+1+2
