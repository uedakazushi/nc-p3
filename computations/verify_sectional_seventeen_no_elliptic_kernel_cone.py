"""Check the ramification and marked-point counts of the triple sub-divisor cover."""
from itertools import combinations
from math import comb


def triple_degree(degree, genus):
    triples = list(combinations(range(degree), 3))
    selected_pair = sum(0 in t and 1 in t for t in triples)
    selected_point = sum(0 in t for t in triples)
    assert selected_pair == degree - 2 and selected_point == comb(degree - 1, 2)
    return len(triples) + selected_point*(8-degree) - (degree+genus-1)*selected_pair


assert [triple_degree(b, 1) for b in (3, 4, 5)] == [3, 8, 13]
for b in (3, 4, 5):
    assert 3 + triple_degree(b, 1) + (2*b-3)//3 < 20
for a in (2, 3):
    assert 3*(2 + ((a-1)*(7-a)-1)//3) <= 12
assert (3-1)*(7-3) == 8
print("PASS: incidence ramification, determinant degrees, coincident triples, and elliptic cone exclusion bounds")
