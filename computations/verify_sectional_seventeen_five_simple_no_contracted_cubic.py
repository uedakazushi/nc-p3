"""Check the axis and residual numerical equalities in the nine-centre cubic case."""
import sympy as sp

a,b,common,miss,used = sp.symbols("a b common miss used")
axis_degree = 3*(a+b)-(used+miss)
relations = {used:2*a+b,miss:b-2*common}
assert sp.expand(axis_degree.subs(relations) - (a+b+2*common)) == 0
possible = [(a,b,m) for a in range(4) for b in range(4) for m in range(2)
            if a+b+2*m==3 and b-2*m>=0]
assert all(a+b==3 and m==0 for a,b,m in possible)
assert 6-2*3==0 and 8-2*3==2
print("Both axis divisors exhaust bidegree (3,3), leaving an impossible positive-degree exceptional residual.")
