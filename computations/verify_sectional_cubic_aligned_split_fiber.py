"""Check the aligned curvilinear tangency and binary degree budgets."""
from sympy import symbols, expand
a, alpha, b, c, t, v = symbols("a alpha b c t v")
Q = a*v + b*v*t + c*v**2
assert expand((t*Q).subs(v, alpha*t)).coeff(t, 2) == a*alpha
assert 4-2-1-1 == 0 and 20-3 > 16
print("PASS: aligned base jet, contracted line degree, and seventeen off-line points")
