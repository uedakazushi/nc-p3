"""Compute the truncated weighted jet space and both conductor valuation profiles."""
from itertools import product
import sympy as sp

basis = sorted(((i,j) for i,j in product(range(4),range(2)) if i+2*j<4),
               key=lambda mon: (mon[0]+2*mon[1],mon))
assert len(basis)==6
c,d = sp.symbols("c d")
columns = []
for i,j in basis:
    terms = {(i+3,j):c, (i+1,j+1):d}
    columns.append([terms.get(m,0) for m in basis])
assert sp.Matrix(columns).rank()==1
for multiplicities in ((1,1),(2,)):
    orders = [2*m for m in multiplicities]
    assert sum(orders)==4 and all(k+1>2*m for m,k in zip(multiplicities,orders))
# Independently realize the bound on two local one-parameter families.
# Their plane equations have distinct double-contact branches or one A4 branch.
x,u,t = sp.symbols("x u t")
families = [(u-(1+t)*x**2)*(u-(2+3*t)*x**2),
            (u-(1+t)*x**2)**2-x**5]
for g in families:
    generators = [g.subs(t,0), sp.diff(g,t).subs(t,0), x*u+x**3]
    gb = sp.groebner(generators,u,x,order="lex")
    assert [p.as_expr() for p in gb.polys] == [u**2,u*x+x**3,x**4]
    # Standard basis: 1, x, x^2, x^3, u.
print("PASS: the weight-three truncation has dimension at least five in the two-branch and cusp profiles")
