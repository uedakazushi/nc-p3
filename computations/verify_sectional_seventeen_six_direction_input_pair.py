"""Check the adjunction relation and incidences in the eight-center Picard lattice."""
import sympy as sp

basis = sp.eye(9)
M, *e = [basis.col(i) for i in range(9)]
metric = sp.diag(1,*([-1]*8))
def dot(a,b):
    return (a.T*metric*b)[0]

P = 4*M - 2*e[0] - 2*e[1] - sum(e[2:6],sp.zeros(9,1))
H = 5*M - 2*sum(e[:3],sp.zeros(9,1)) - sum(e[3:],sp.zeros(9,1))
K = -3*M + sum(e,sp.zeros(9,1))
A = M-e[0]-e[1]
v1,v2 = (M-e[i]-e[2] for i in (0,1))
assert (K+H)-(P+M-H) == v1+v2-e[6]-e[7]
assert all(dot(v,H)==1 and dot(v,A)==0 for v in (v1,v2))
assert v2-v1 == e[0]-e[1] and dot(H,v2-v1)==0
assert v2-A == e[0]-e[2] and dot(H,v2-A)==0
assert dot(H,A)==1
print("PASS: adjunction, degree-two divisors, proximity and cusp direction dichotomy")
