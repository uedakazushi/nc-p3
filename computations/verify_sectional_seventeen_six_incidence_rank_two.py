"""Check the budgets after removing a nonconstant left kernel."""
from math import comb

assert 7+3*4 < 20
assert [d for d in range(7) if 3+3*(6-d)>=20] == [0]
assert 7 < comb(3+2,2)
assert 7+3+3*(2*1+2-1) == 19
print("PASS: improved minor budgets exclude a stationary section and the linear common-factor case")
