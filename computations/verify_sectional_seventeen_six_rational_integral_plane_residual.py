"""Check the marked-point budget and the binary resultant, including a double root."""
import sympy as sp

assert 3*3 + 2 + max(3+4, 6+2) == 19
assert 20-3*3-8-2 == 1
t, r, s, a, b, k = sp.symbols("t r s a b k")
for second in (s, r):
    h = (t-r)*(t-second)
    assert sp.expand(sp.resultant(a*t+b, h*k, t)-k*(a*r+b)*(a*second+b)) == 0
print("PASS: nineteen-mark exclusion and residual trace for distinct and doubled fibres")
