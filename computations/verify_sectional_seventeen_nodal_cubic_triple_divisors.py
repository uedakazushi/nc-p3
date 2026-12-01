"""Intersection numbers for universal binary cubic sub-divisors and conductor costs."""
from sympy import Poly, binomial, expand, symbols

z, x, t, u = symbols("z x t u")
for e, expected in ((4,12),(5,16)):
    b = 8-2*e
    plane = sum(binomial(e-3+i,i)*z**i*x**(3-i) for i in range(4))
    conic = sum(binomial(2-b,i)*(-z)**i*(2*x)**(3-i) for i in range(4))
    number = Poly(plane*conic,z,x).coeff_monomial(z**3*x**3)
    assert number == expected
    off = 20-(6+3*(5-e)+1)
    on = min(2*(e-2)-1,4)
    assert off+on == number+1
# Residual factor under addition Sym^3 x P^1 -> Sym^4, including multiple roots.
for quartic in (t**4,(t-1)**2*(t+2)**2,t*(t-1)*(t+2)*(t-4)):
    quotient, remainder = Poly(quartic,t).div(Poly(t-u,t))
    assert expand(quotient.as_expr()*(t-u)+remainder.as_expr()-quartic) == 0
    assert expand(remainder.as_expr()-quartic.subs(t,u)) == 0
print("Triple-divisor Chern counts 12 and 16, conductor deficits and quartic residual fibres verified.")
