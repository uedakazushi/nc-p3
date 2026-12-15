"""Exact torus degeneration and closed orbit check for the nodal Walsh locus."""
from itertools import product
from sympy import Matrix, S
from verify_nodal_quartic_orbits import b, c, cut

assert __debug__
words = list(product(range(4), repeat=4))
weight = (-1, 0, 1, 0)
X = dict(zip(words, cut(1, b, c, -b**2-c**2, S(-1))))
assert all(sum(weight[i] for i in w) >= 0 for w in words if X[w])
A = {w: v.subs({b:0, c:0}) for w, v in X.items()}
for (i,j,k,l), v in A.items():
    assert v == A[k,j,i,l] == A[i,l,k,j]
W = {w:v for w,v in A.items() if v and sum(weight[i] for i in w)==0}
assert len(W)==28
for j in range(4):
    # No two words differ at just one position. Multiply u,y by 2^(1/4).
    assert len({w[:j]+w[j+1:] for w in W}) == len(W)
    norms = [sum(v**2 * 2**((w.count(0)+w.count(2))//2)
                 for w,v in W.items() if w[j]==i) for i in range(4)]
    assert norms == [16]*4
def entry(w,j,r,s):
    return W.get(w[:j]+(s,)+w[j+1:],0) if w[j]==r else 0
orbit = Matrix([[entry(w,j,r,s) for j,r,s in product(range(4),repeat=3)]
                for w in words])
assert orbit.to_DM().rank()==60
print('PASS nonnegative weights, endpoint axes, balanced closed limit, h=1')
