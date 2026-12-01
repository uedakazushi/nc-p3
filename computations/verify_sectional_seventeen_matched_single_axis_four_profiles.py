"""Verify the simple-root cubic, complete-chain line test, and axis parity."""
from collections import Counter
from itertools import combinations_with_replacement, product
import sympy as sp
from verify_sectional_seventeen_matched_finite_vertex_profiles import profiles

u, v, s, a, b, c, t0, t1 = sp.symbols('u v s a b c t0 t1')
beta = t0*u + t1*v
# Entries a,b,c denote linear normal forms, hence are independent of s.
M = sp.Matrix([[0,beta,a], [beta,b,c], [a,c,s]])
assert sp.expand(M.det()).coeff(s) == sp.expand(-beta**2)

counts = Counter()
for x, parts in profiles():
    pure = [i for i,(t,v) in enumerate(parts) if i and t and v == 0]
    if x != 2 or len(pure) != 2:
        continue
    eps = tuple(v - int(b == 0) for b, (t,v) in enumerate(parts))
    lengths = tuple(2*t+e for (t,_), e in zip(parts, eps))
    mixed = [i for i,((t,_), e) in enumerate(zip(parts,eps)) if t and e]
    supports = []
    for mask in product(range(2), repeat=len(parts)):
        sites = tuple(i for i, on in enumerate(mask) if on and lengths[i])
        if sum(lengths[i] for i in sites) == 4 and sum(eps[i] for i in sites) <= 1:
            supports.append(sites)
    supports = set(supports)
    if mixed:
        assert len(mixed) == 1 and supports == {tuple(pure)}
    else:
        long, = [i for i in pure if lengths[i] == 4]
        assert supports == {(long,)}
    counts[bool(mixed)] += 1
assert counts == {False:4, True:3}

axis_degrees = set()
for degree in range(3, 5):
    for weights in combinations_with_replacement(range(degree+1), 8):
        if sum(weights) == 4*degree-5 and sum(m*m for m in weights) <= degree**2:
            axis_degrees.add(degree)
assert axis_degrees == {3}
assert all(3-2*i-2*j != 0 for i,j in product(range(4), repeat=2))
print('Four unmixed and three mixed profiles eliminated; cubic-axis parity verified.')
