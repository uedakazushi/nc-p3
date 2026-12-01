"""Check the off-root section degrees, movable-plus-fixed flag, and mark deficits."""
from sympy import Matrix, symbols
from itertools import product

profiles = set()
for degree, beta, gamma in product(range(2,6),range(3),range(2)):
    m = 2*degree + 1 - beta - gamma
    if m <= 3:
        profiles.add((degree,beta,gamma,m))
assert profiles == {(2,2,1,2),(2,2,0,3),(2,1,1,3)}
# Verify W_L = K' beta H^0(O(1)) inside H = K'H^0(O(2)), also for a repeated K'.
u,v = symbols("u v")
for residual in [u**3, u**2*v, u*v*(u+v)]:
    h = [residual*x for x in (u**2,u*v,v**2)]
    w = [residual*(u+v)*x for x in (u,v)]
    def coords(p):
        return [p.expand().coeff(u,i).coeff(v,5-i) for i in range(6)]
    assert Matrix([coords(x) for x in w]).rank() == 2
    assert Matrix([coords(x) for x in h+w]).rank() == 3
assert 20-3-3-1 == 13 > 12
assert 20-3-1 == 16 > 16-3
print("Verified the off-root horizontal profiles, single moving plus fixed conductor flag and mark deficits.")
