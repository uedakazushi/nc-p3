"""Check the parity and remaining local fibre partitions."""
from itertools import product
for cover in (1,2,3):
    profiles=[(central,away) for central,away in product(range(1,4),range(4))
              if central%2 == 1 and away%2 == 0 and
              central+away==3 and central>=cover]
    assert set(profiles)==({(1,2),(3,0)} if cover==1 else {(3,0)})
for k,other in ((1,(1,1)),(1,(2,)),(2,(1,))):
    assert k+sum(other)==3
# At a transverse pair, vanishing to order >=2 on both axes kills the
# entire first jet and leaves at least these monomials in the smooth fibre.
assert len([(i,j) for i,j in product(range(2),repeat=2) if i+j<2])==3
print("Only contact one admits a split positive inverse cycle; one degree-one and one degree-two component.")

from sympy import Matrix, expand, symbols
a = symbols("a")
# Put the two projective isomorphisms on the skew exterior line into
# coordinates where the value and its derivative at B are the following.
point = Matrix([[1,0],[0,0]])
tangent = Matrix([[0,1],[1,0]])
assert expand((point+a*tangent).det()) == -a**2
assert tangent.det() != 0
print("A non-ruling Segre tangent has its contact point as its only rank-one point.")

# J=P0+t-N, and the distinguished B is off M,J, simple on N.
for dt,dn in product(range(-1,4),repeat=2):
    pm,pj,pn = 3-dt,2+dt-dn,2+dn
    if pm>=3 and pj>=2:
        assert dn<=dt<=0 and pn<=2
print("Connected planar degree-two inverse and residual evaluation force the degree-three inverse to disconnect.")
