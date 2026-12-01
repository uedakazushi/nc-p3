"""Check the two common-point triple-incidence degrees and the proximate fibre jet."""
from sympy import Matrix, expand, series, symbols

x, h, u, t, w, a, b = symbols("x h u t w a b")

def chern(n, i):
    return series((1-x)**(2-n),x,0,4).removeO().expand().coeff(x,i)

for e, expected, marks in [(4,12,14),(5,16,17)]:
    twist = 8 - 2*e
    incidence = sum(chern(e,i)*x**i*h**(3-i) for i in range(4))
    rank_drop = chern(twist,2)*x**2 + 3*h*chern(twist,1)*x + 7*h**2
    number = expand(incidence*rank_drop).coeff(x,3).coeff(h,2)
    assert number == expected < marks
    assert min(4+twist,e+twist,2*(e-2)+twist) >= 2
assert expand((a*t+b*u).subs(u,w*t**2)).coeff(t,1) == a
# Coprime quadratics u^2,t^2 times all quadratics span the five quartic monomials.
quadratics = [u**2,u*t,t**2]
rows = [expand(f*g) for f in (u**2,t**2) for g in quadratics]
assert Matrix([[p.coeff(u,i).coeff(t,4-i) for i in range(5)] for p in rows]).rank() == 5
print("Common-point triple-incidence lengths 12 and 16, radial fibre jet and interpolation verified.")
