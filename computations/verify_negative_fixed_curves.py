"""Check cyclic point derivatives at reflected collisions over QQ(t,c)."""
from itertools import permutations
from sympy import cancel, factor_list, fraction, prod
from verify_split_repeated_surface import S as t, C as c, surface

assert __debug__
W = surface(t, c)
support = set(permutations(range(4))) | {(a,(a+2)%4)*2 for a in range(4)}
assert set(W)==support
for value in W.values():
    for f in fraction(cancel(value)):
        assert f != 0
        for p,e in factor_list(f)[1]:
            assert cancel(t*c*(t**4-1)/p).is_polynomial(t,c)

def cyclic_product(word):
    return prod(W[word[j:]+word[:j]] for j in range(4))

for a,b,d in [(0,1,2),(0,3,-2),(2,1,-2),(2,3,2)]:
    r,s = sorted({0,1,2,3}-{a,b})
    assert cancel(cyclic_product((a,b,r,s))/cyclic_product((b,a,r,s))-c**d)==0
print('PASS 28 words, units, and four cyclic transfer factors')
