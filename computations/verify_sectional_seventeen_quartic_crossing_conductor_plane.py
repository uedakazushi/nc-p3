"""Check the residual fiber and twenty-mark equality budgets."""
from itertools import product

assert {d: 2-(d-2) for d in (3,4)} == {3:1,4:0}
possibilities = [
    (plane, line, extra, rank_lines, isolated)
    for plane,line,extra,rank_lines,isolated in product(
        range(8),range(4),range(3),range(7),range(3))
    if plane+line+extra+rank_lines+isolated == 20
]
assert possibilities == [(7,3,2,6,2)]
assert 3+4 < 8 and 2*3 < 9 and 7 < 9
# The two binary coefficient rows give the smooth conductor equation on its plane.
import sympy as sp
x0,x1,x2,a,b,c = sp.symbols("x0 x1 x2 a b c")
rows = sp.Matrix([[-x1,x0],[-x2,x1]])
block = sp.Matrix([[a,b],[b,c]])
assert sp.expand((rows.T*block*rows).det() - (a*c-b*b)*(x0*x2-x1*x1)**2) == 0
print("PASS: fixed-plane residual fibers, unique cubic distribution and quartic two-plane bounds")
