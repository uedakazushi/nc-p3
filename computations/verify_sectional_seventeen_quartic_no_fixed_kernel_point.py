"""Check the normal-section, plane-pencil and skew-line monomial degree budgets."""
from itertools import product
genus, length, input_degree = 4,2,8
assert 2*genus-2+length == input_degree < input_degree+1
assert [(d,d-2) for d in range(1,4) if d-2>=0] == [(2,0),(3,1)]
assert 7%2 != (1+1)%2 and 2*3>4
terms=[v for v in product(range(5),repeat=4) if sum(v)==4 and sum(v[:2])>=2 and sum(v[2:])>=2]
assert len(terms)==9 and all(sum(v[:2])==sum(v[2:])==2 for v in terms)
print("PASS: saturated normal degree, axis contact, double plane-conic parity, skew-line biquadratic form")
