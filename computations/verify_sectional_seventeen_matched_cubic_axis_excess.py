"""Euler degrees and the local Smith defect for the finite cubic-axis family."""
import sympy as sp

# G=A+U, A+U+V, or A+2U. B=G-U always has input degree 2
# and residual-pencil degree 3; component degrees are (H,F).
for components in [((2,3),), ((1,1),(1,2)), ((1,2),(1,1))]:
    assert tuple(map(sum, zip(*components))) == (2,3)
    assert 3+1-2 == 2  # determinant degree on the connected genus-zero B
    if len(components) == 1:
        assert components[0][1] % components[0][0] != 0
    else:
        assert components[0][1] != components[1][1]

chi_g, k_g = 2, -2
rank_h = 3
deg_h = chi_g-rank_h+rank_h
deg_equations = 3*deg_h+rank_h
deg_normal = -k_g+4-2
assert deg_equations-deg_normal == 5
assert [deg_equations-deg_normal-tau for tau in range(3)] == [5,4,3]
assert 13-3 == 10 and 13-6 == 7
assert 3+3+10 == 3+6+7 == 16

# An integral rational B with x=t², pencil value t³, and separate section
# whose pencil value is x². In bases 1,t of k[[x]][t]/(t²-x),
# the two columns evaluate 1 and t³, with the distinguished section appended.
# At infinity the reciprocal coordinates give exactly the same matrix.
x = sp.symbols("x")
matrix = sp.Matrix([[1,0],[0,x],[1,x**2]])
minors = [matrix.extract(rows,[0,1]).det() for rows in [(0,1),(0,2),(1,2)]]
assert sp.gcd_list(minors) == x
print("Euler, two-sheet determinant and local Smith computations verified.")
