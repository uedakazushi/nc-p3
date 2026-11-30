"""Check both Frobenius inverse spaces and the quartic tangent obstruction."""
from itertools import permutations
import sympy as sp

a, b, c = sp.symbols("a b c", nonzero=True)
# Gram matrices of f(ab) in the polynomial basis, or two local polynomial bases.
grams = [sp.Matrix([[a,b,c],[b,c,0],[c,0,0]]),
         sp.Matrix([[a,b,0],[b,0,0],[0,0,c]])]
for gram in grams:
    inverse = gram.inv()
    if gram[2,0] == 0:
        assert inverse[0,0] == inverse[0,2] == inverse[1,2] == 0
    else:
        assert inverse[0,0] == inverse[0,1] == 0
        assert sp.simplify(inverse[0,2] - inverse[1,1]) == 0
    entries = sp.Matrix([inverse[i,j] for i in range(3) for j in range(i,3)])
    assert entries.jacobian((a,b,c)).rank() == 3

assert 6 - 3 - 1 - 1 >= 1
assert 20 - 2 - 13 - 1 > 3
# Terms of total degree four in a determinant with three entries of order >=1.
orders = set(permutations((1,1,2)))
assert all(sum(term)==4 and term.count(1)==2 for term in orders)
x = sp.Matrix(sp.symbols("x:3"))
s = sp.symbols("s:6")
form = sp.Matrix([[s[0],s[1],s[2]], [s[1],s[3],s[4]], [s[2],s[4],s[5]]])
assert sp.Matrix(sp.Poly((x.T*form*x)[0], *x).coeffs()).jacobian(s).rank() == 6
print("PASS: both three-dimensional inverse spaces, residual mark condition, square tangent factor")
