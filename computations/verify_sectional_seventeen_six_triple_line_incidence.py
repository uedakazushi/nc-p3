"""Check the incidence row identity, binary determinant degrees and mark budgets."""
import sympy as sp

a,b,g,z=sp.symbols("a b g z")
assert sp.expand(b*(g*a*z**2)-a*(g*b*z**2)) == 0
for m, exception in [(1,7),(2,3)]:
    degrees=(m+1,m+1,m+2)
    determinant=sum(degrees)
    maximum=max(detour + 3*drops for drops in range(determinant//2+1)
                for detour in range(determinant-2*drops+1))
    assert maximum + exception < 20
    assert tuple(determinant-k for k in degrees) == (2*m+3,2*m+3,2*m+2)
print("PASS: residual row identity, determinant weights, rank-drop and mark budgets")
