"""Check the sectional intersection lattice at maximal kernel-map degree."""
from fractions import Fraction

for surface_degree, expected_degree in [(2, 3), (3, 2)]:
    m = (49 // surface_degree) // 8
    assert m == expected_degree and 49 // surface_degree == 8*m

for j in (1, 3):
    ell = Fraction(j+3, 2)
    candidates = []
    for a in range(8):
        b = 7-a*(ell-j)
        if -j*a*a+2*a*b == 16:
            candidates.append((a, b))
    assert candidates == [(2, 2*ell+1)]
assert (16-7) % 2 == 1
assert [(a, 7-a) for a in range(4) if 2*a*(7-a) == 24] == [(3, 4)]
assert [a for a in range(8) if 14*a-2*a*a == 24 and 7-2*a >= 0] == [3]
print("Index equalities, cubic parity and ruled maximal-degree classes verified")
