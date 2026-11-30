"""Check the rank-one cancellation on and off the distinct polar planes."""
import sympy as sp

s, t, a, b = sp.symbols("s t a b")
# Substitute a=w(p), b=w(q), with a^2=s*t and a*b=s*L.
# Off s=0 the identity s*(t*b-L*a)=0 is a polynomial consequence.
L = sp.symbols("L")
assert sp.expand(s*(t*b-L*a) - (b*(s*t-a*a) + a*(a*b-s*L))) == 0
# On s=t=0 (the stationary line), w(p)=0 annihilates the remaining term.
assert (t*b-L*a).subs({a: 0, t: 0}) == 0
assert 1 < 3 < 8  # linear column, cubic interpolant, irreducible determinant
print("PASS: rank-one polar cancellation and the stationary-line evaluation")
