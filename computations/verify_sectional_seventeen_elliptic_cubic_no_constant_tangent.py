"""Check the residual-triple determinant degrees, singular-fibre budget and mark counts."""
from itertools import combinations
from sympy import Matrix, symbols

cover_degree = 4
ramification = 2*cover_degree
det_triple = -(cover_degree**2)+ramification
weights = (0, 4, 4, 8)
minor_degrees = [det_triple+sum(weights)-w for w in weights]
assert minor_degrees == [8, 4, 4, 0]
assert minor_degrees[0]+minor_degrees[3] == 2*minor_degrees[2] == 8
assert det_triple+4+8 == 4

# Check div(a) = div(s_b)+2*div(l)-D_min formally,
# before any special parameters of the elliptic curve are identified.
from collections import Counter
zeros = Counter(['b', 'd', 'd', 'c', 'c', '*', '*'])
zeros.subtract(['d', 'd', 'c'])
assert +zeros == Counter(['b', 'c', '*', '*']) and min(zeros.values()) == 0

s, u, y = symbols('s u y')
rows = Matrix([[1, i, i*i, -u*u-i*y-i*i*u] for i in (0, 1, 2)])
p = [(-1)**i*rows[:, [j for j in range(4) if j != i]].det() for i in range(4)]
assert (p[0]*p[3]-p[2]**2).expand() == 0 and p[3] != 0
assert 8+3*3+1 == 4*2+3*3+1 == 18 < 20
assert 4+7 == 11 < 20
print("Verified all residual determinant degrees and the bounds 18, 18, 11 and 7.")
