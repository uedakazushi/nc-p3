"""Check the trace on the plane cluster and both terminal exceptional graphs."""
from sympy import diag, Matrix

# Total transform basis h, e_O, and the seven common centers.
pairing = diag(1, *([-1]*8))
h = Matrix([4, -1, *([-1]*7)])
l = Matrix([4, -2, *([-1]*7)])
canonical = Matrix([-3, *([1]*8)])
assert list(2*l-canonical-2*h) == [3, -3, *([-1]*7)]
assert (h.T*pairing*l)[0] == 7
assert [(n, m) for n in range(1, 8) for m in range(3)
        if m <= n and 2+2*m == 3+n] == [(1, 1), (3, 2)]
# Fiber on the three blowups of the original F1 ruling. Its first two
# centers lie on that ruling, the last is free on the second exceptional.
local = diag(0, -1, -1, -1)
ruling = Matrix([1, -1, -1, 0])
first = Matrix([0, 1, -1, 0])
second = Matrix([0, 0, 1, -1])
last = Matrix([0, 0, 0, 1])
assert [(v.T*local*second)[0] for v in (ruling, first, second, last)] == [1, 1, -2, 1]
assert ((2*ruling+first+second).T*local*second)[0] == 1
print("PASS: trace class, chain lengths, exceptional incidence and normal multiplicity contradiction")
