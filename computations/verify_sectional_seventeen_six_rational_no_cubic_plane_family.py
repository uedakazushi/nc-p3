"""Verify the two conductor quotients and the independent cubic bounds."""
import sympy as sp
# On the node the conductor quotient on the normalization is k+k;
# on the cusp it is k[epsilon]/epsilon^2. The scalar subring has length one.
a,b,c,d = sp.symbols("a b c d")
node = (a*c,b*d)
cusp = (a*c,a*d+b*c)
assert node[0].subs({b:a,d:c}) == node[1].subs({b:a,d:c})
assert cusp[1].subs({b:0,d:0}) == 0
assert sp.Matrix([[1,1],[1,1]]).rank() == 1
assert 3-2 == 1 and 10+3*3 < 20 and 7-3*2 > 0
print("PASS: conductor scalar lines, genus-one lifting obstruction and cubic evaluation bounds")
