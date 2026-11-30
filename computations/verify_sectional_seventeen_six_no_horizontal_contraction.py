"""Check the degree-three shadow and the four types of residual cone count."""
from itertools import combinations, combinations_with_replacement

monomials = list(combinations_with_replacement(range(4),2))
def shadow(forms):
    return {tuple(sorted((*form,i))) for form in forms for i in range(4)}
for size, minimum, conditions in [(2,7,6),(3,9,8)]:
    assert min(len(shadow(forms)) for forms in combinations(monomials,size)) == minimum > conditions
required = 20 - 3 - 2
for k in range(7):
    for m in range(k+1):
        for e in range(m+1):
            assert 2*(6-k)-e+2*m+e+1 < required
for e in range(3):
    assert 6+3*e+(4-e)+(e==0) < required
for e in range(5):
    assert 3*e+(6-e) < required
print("PASS: quadratic shadows, two exceptional points, and every residual quartic cone budget")
