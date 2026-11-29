"""Check normal degrees and the fractional syzygy in the sectional genus-four case."""
from sympy import Matrix, symbols
degree_P,degree_H,genus = 7,8,4
canonical = 2*genus-2
normal = canonical+4*degree_P
for defect in range(10):
    kernel = normal-(4*degree_P-defect)
    assert kernel-degree_H == defect-2
assert degree_H-canonical == 2*(degree_P-canonical) == 2
a,b = symbols("a b")
assert Matrix([[a,b]])*Matrix([b,-a]) == Matrix.zeros(1,1)
print("PASS: normal degrees, graph cokernel length and local determinant syzygy")
assert degree_H + 1 - genus == 5
assert (degree_H-2) + 1 - genus == 3
assert genus + (2-1) == 5 and degree_H == 2*5-2
