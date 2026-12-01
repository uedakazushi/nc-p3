"""Check the divided difference and the discriminant for three rank-one values."""
from itertools import product
import sympy as sp

n1, n2, n, z = sp.symbols("n1 n2 n z")
A, B, C, D = sp.symbols("A B C D")
entry = A*n**2 + (B+C*z)*n + D*z**2
difference = sp.cancel((entry.subs(n,n1) - entry.subs(n,n2))/(n1-n2))
assert sp.expand(difference.subs(n1,n).subs(n2,n) - entry.diff(n)) == 0

u, v, a, b, c = sp.symbols("u v a b c")
binary = u*(u-v)*a**2 + v*(v-u)*b**2 + u*v*c**2
assert [binary.subs({u:x,v:y}) for x,y in ((1,0),(0,1),(1,1))] == [a**2,b**2,c**2]
signs = sp.prod(c-ep*a-eq*b for ep,eq in product((1,-1), repeat=2))
assert sp.expand(sp.discriminant(binary,u) - v**2*signs) == 0
print("Verified the symmetric quadratic divided difference and the four sign planes.")

# Opposite choices on the two distinct transverse directions force a mixed term.
A, B, X, Y = sp.symbols("A B X Y")
assert sp.expand((A*X-B*Y)**2 - (A*X+B*Y)**2) == -4*A*B*X*Y
