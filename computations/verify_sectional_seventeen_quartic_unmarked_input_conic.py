"""Check the conductor-conic syzygies and the rank-one / split discriminant identities."""
import sympy as s

a,b,c,d,e,f,g,h,t,u = s.symbols("a b c d e f g h t u")
x0,x1,x2 = s.symbols("x0 x1 x2")
L0, L1 = u*x0-t*x1, u*x1-t*x2
assert all(s.expand(v.subs({x0:t*t,x1:t*u,x2:u*u})) == 0 for v in (L0,L1))
assert s.Matrix([[1,0,d],[0,0,e],[d,e,f]]).det() == -e*e
assert s.expand((a*d+b*c)**2-4*a*c*b*d-(a*d-b*c)**2) == 0
q = (a*t+b*u)**2 + h*h*(c*t*t+2*d*t*u+e*u*u)
disc = s.discriminant(q,t)
assert s.expand(disc).subs(h,0) == 0 and s.expand(s.diff(disc,h)).subs(h,0) == 0
print("PASS: Veronese syzygies, rank-one normal block and split binary discriminant")
