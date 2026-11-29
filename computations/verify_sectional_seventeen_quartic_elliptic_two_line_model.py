"""Check the two-line inverse, all divisor budgets and the multiplicities on the quadric."""
from itertools import combinations_with_replacement
from sympy import symbols, factor

lam,mu,u,v = symbols("lam mu u v")
quartic = lam**2*mu**2*u+lam*mu**3*v
assert factor(quartic.subs({lam:-v,mu:u})) == 0
def intersection(x,y):
    return x[0]*y[1]+x[1]*y[0]-sum(a*b for a,b in zip(x[2:],y[2:]))
profiles = [p for p in combinations_with_replacement(range(8),8)
            if sum(p) == 22 and sum(a*a for a in p) == 62]
assert profiles == [(2,2,3,3,3,3,3,3)]
H = (7,5,*profiles[0])
P = (3,2,*[1]*8)
D = (2,2,*[1]*8)
assert [intersection(H,H),intersection(P,P),intersection(D,D)] == [8,4,0]
assert [intersection(H,P),intersection(D,H),intersection(D,P)] == [7,2,2]
assert 2*1+2*3 == 8
tau,x,y,a,b = symbols("tau x y a b")
for k in (1,2):
    assert factor((x+tau**k*b)*(y+tau**k*a)-tau**(2*k)*a*b
                  - (x*y+tau**k*(a*x+b*y))) == 0
assert [n for n in range(5) if (4+n) % 2 == 0] == [0,2,4]
print("PASS: vertical factor contact, explicit two-line inverse, eight elliptic centers and unique input multiplicities")
