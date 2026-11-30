"""Check the bordered determinant, plane-pencil multiplicities and cubic kernel degree."""
from itertools import combinations_with_replacement, product
import sympy as sp

r, z, c = sp.symbols("r z c", nonzero=True)
v = sp.Matrix([1, 3, -2, c*z])
B = sp.Matrix([[r,z,0], [z,1,2], [0,2,r+z]])
N = v*v.T/c + r*sp.diag(B, 0)
assert sp.cancel(N.det()-c*z*z*r**3*B.det()) == 0
# Model coincidences of the two fixed points and the unordered conic section.
for fixed in product(range(4), repeat=2):
    for sec in combinations_with_replacement(range(4), 2):
        counts = [fixed.count(i) + 2*sec.count(i) for i in range(4)]
        assert sum(counts) == 6
        assert all(i in sec for i, count in enumerate(counts) if count >= 3)
        if counts.count(3) == 2:
            assert sorted(fixed) == list(sec)
        if 6 in counts:
            assert fixed[0] == fixed[1] == sec[0] == sec[1]
assert [m for m in range(3) if 6 - 2*m == 2] == [2]
print("PASS: bordered determinant, all contact distributions and integral cubic kernel degree")
