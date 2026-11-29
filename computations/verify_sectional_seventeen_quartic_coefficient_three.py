"""Check the remaining direction length budget and the D_n simple-root coordinates."""
from itertools import combinations, product

allowed = [(k, fixed, k-fixed)
           for k in (2,3) for fixed in (3,4) if k >= fixed]
assert allowed == [(3,3,0)]
assert 5-3 == 2
for rank in range(4, 17):
    for (i,j), (s,t) in product(combinations(range(rank),2), product((-1,1), repeat=2)):
        v = [0]*rank
        v[i], v[j] = s, t
        partials = [sum(v[:k]) for k in range(1,rank-1)]
        tails = [(sum(v[:-1]) + sign*v[-1])//2 for sign in (-1,1)]
        assert max(map(abs,partials+tails)) <= 2
print("PASS: unique local length split and no coefficient-three vector in the checked D-type root lattices")
assert 12 - 6*6 + 9*2 == 4*(-2)-4*(-1)-2 == -2*3 == -6
