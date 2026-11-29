"""Check boundary restriction at a residual parameter, including the point at infinity."""
import sympy as sp

s,t,a,b = sp.symbols("s t a b")
# Multiplication by b*s-a*t, from binary linears to binary quadratics in monomial order.
multiply = sp.Matrix([[b,0],[-a,b],[0,-a]])
evaluation = sp.Matrix([[a*a,a*b,b*b]])
assert evaluation*multiply == sp.zeros(1,2)
assert all(multiply.subs({a:i,b:j}).rank() == 2 for i,j in [(1,0),(0,1),(1,1)])
assert 2*3 + 2 < 9
print("PASS: residual-divisor boundary annihilation and the rank-two mark bound")
