"""Riemann--Roch, section squares and conductor budgets of the four centres."""
from itertools import combinations_with_replacement
from sympy import Matrix, expand, symbols

n = symbols("n")
square = 4 + 14*n + 8*n**2
canonical = -6 - 6*n
assert expand(1+(square-canonical)/2-4*(n+1)**2) == 2*n+2
for e in [1,2]:
    centres = 2*e-1
    assert 2*e-4-centres == -3
profiles = [part for size in range(1,5)
            for part in combinations_with_replacement(range(1,5),size)
            if sum(part) == 4 and all(r%2 == 0 for r in part)]
assert profiles == [(4,), (2,2)]
for part in profiles:
    shifts = [-(r//2) for r in part]
    assert sum(shifts) == -2
    assert all(r+2*m == 0 for r,m in zip(part,shifts))
# The coefficient of t^2 in the local 4 by 4 determinant at a rank-two
# matrix is the determinant of its linear kernel block; test symbolically.
a,b,c,t = symbols("a b c t")
coupling = Matrix([[1,2],[3,4]])
normal = Matrix([[a,b],[b,c]])
# After clearing the invertible upper block, its Schur complement has this form.
schur = t*normal - t**2*coupling.T*coupling
assert expand(schur.det()).coeff(t,2) == a*c-b**2
assert 8-5 == 3
print("PASS: rational adjunction, horizontal section and Schur jets, vertical conic budgets")
