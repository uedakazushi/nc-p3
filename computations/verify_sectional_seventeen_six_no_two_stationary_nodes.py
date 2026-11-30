"""Check the two plane factors, the cubic cancellation, and both vertex types."""
import sympy as sp

h,a,c,t,lam,mu = sp.symbols("h a c t lam mu")
# Distinct lines on h=0 are a=0 and c=0.  A form double along
# the first and vanishing along the second has basis h^2, h*a.
basis = [h*h,h*a,a*a]
assert [g for g in basis if g.subs({h:0,c:0}) == 0] == basis[:2]
# Off the plane the mark equations are h*a = lambda*t^2 and
# h*c = lambda*mu*t.  The cubic column's scalar vanishes even at t=0.
assert sp.expand((c*t-a*mu)*h - (h*c-lam*mu*t)*t
                 + (h*a-lam*t*t)*mu) == 0

w,z,B,C,b,d = sp.symbols("w z B C b d")
fiber = C*w*w+(B+b*z)*w+z*(1+d*z)
assert sp.factor(sp.discriminant(fiber.subs(z,0),w)) == B**2
assert sp.diff(fiber,z).subs({z:0,w:0}) == 1
assert sp.diff(sp.discriminant(fiber.subs(B,0),w),z).subs(z,0) == -4*C
assert sp.factor(fiber.subs({z:0,w:-B/C})) == 0
assert sp.diff(fiber,w).subs({z:0,w:-B/C}) == -B
print("PASS: crossed-polar syzygy at rank-one marks and special fiber splitting/ramification")
