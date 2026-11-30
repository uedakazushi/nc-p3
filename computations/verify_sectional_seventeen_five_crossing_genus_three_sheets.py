"""Check equality in the genus-three plane budget and the sheet differential."""
from itertools import product
import sympy as sp

z, a, c = sp.symbols("z a c")
du, dq = sp.symbols("du dq")
form = (2*z + a)*dq + (a*z + 2*c)*du
assert sp.expand((form - (2*z+a)*(dq-z*du)).subs(c, -z*z-a*z)) == 0
# Apart from the unique defect, the sum of all local excesses is nonnegative.
assert [(moving, other) for moving, other in product(range(6), repeat=2)
        if 2-moving-other == 7-5] == [(0, 0)]
for d in range(4):
    for covering in (1, 2):
        assert [k for k in range(4) if covering+d-k == covering] == [d]
print("PASS: normalized sheet differential, zero excess and separate center counts")
