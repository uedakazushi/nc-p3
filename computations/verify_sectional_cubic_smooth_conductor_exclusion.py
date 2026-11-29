"""Check the doubled-center normal orders and a transverse anticanonical intersection."""
from collections import Counter
from itertools import product
from sympy import Matrix, Poly, symbols

def line(p, q):
    return Matrix([*p, 1]).cross(Matrix([*q, 1]))

def projective(vector):
    return tuple(vector/next(k for k in vector if k != 0))

# C meets R at s; the infinitely near condition at p lies along C.
s, e, z, p = (0,0), (1,0), (2,0), (0,1)
first = [line(s,p), line(e,(2,3)), line(z,(1,2))]
second = [line(e,z), line(p,(2,2)), line(p,(3,3))]
intersections = Counter(projective(a.cross(b)) for a,b in product(first,second))
for point, multiplicity in [(p,2),(s,1),(e,1),(z,1)]:
    assert intersections.pop(projective(Matrix([*point,1]))) == multiplicity
assert list(intersections.values()) == [1]*4

u, w, j, a, b, k = symbols("u w j a b k")
# h=R F_p C², with R a unit at p and C=w*u². Divide by u².
h = u*(w*u**2)**2/u**2
t = j*u**2
assert Poly(h*(a+b*u)+k*t**2,u).nth(3) == w**2*a
assert Poly(t*u**2,u).nth(3) == 0
print("PASS: four transverse extra points and the cubic leading coefficient on the ramified exception")
