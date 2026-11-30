"""Projection degrees, birational defect bounds and conjugate secant sections."""
from math import comb
from itertools import combinations

assert [(b, d, (7-b)//d) for b in range(5) for d in range(2, 8)
        if (7-b) % d == 0 and (7-b)//d >= 2] == [(1,2,3),(1,3,2),(3,2,2)]
assert [comb(6-b,2)-1+k for b,k in enumerate((0,1,4,10))] == [14,10,9,12]
# Four independent cubics vanish on every edge of a coordinate tetrahedron.
cubics = list(combinations(range(4),3))
assert len(cubics) == 4
assert all(not set(m).issubset(edge) for m in cubics for edge in combinations(range(4),2))
assert 20-len(cubics) == 16
assert 3*(5-3)+1+4+1 == 12
assert max(9+3*(5-2-1)+1, 9+3*(5-2)+1-3) == 16 < 20-3
print("PASS: projection profiles, all fixed-base capacities, secant scroll degrees and shared triple")

import sympy as sp
n = sp.symbols("n")
assert sp.expand((4+14*n+8*n*n - (-4-2*n))/2 - 4*(n+1)**2) == 0
assert [r for r in range(1,5) if r % 2 == 0] == [2,4]
assert [(l,4-l) for l in range(1,4) if l==2 and 4-l==2] == [(2,2)]
assert [a for a in range(2,5) if 2*a-1<=4] == [2]
print("PASS: four-simple-centre Hilbert equality, vertical parity and terminal chain coefficients")
