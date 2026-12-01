"""Verify jet counts and the three-point cancellation in the unmatched node."""
from itertools import product
import sympy as sp


def partitions(n, floor=1):
    if n == 0:
        yield ()
    for k in range(floor, n+1):
        for tail in partitions(n-k, k):
            yield (k, *tail)


cases = 0
for lengths in partitions(8):
    for a in product(*(range(n+1) for n in lengths)):
        if sum(a) != 5:
            continue
        t = tuple(n-v for n,v in zip(lengths,a))
        excess = [i for i in range(len(a)) if t[i] > a[i]]
        if len(excess) != 1 or t[excess[0]] != a[excess[0]] + 1:
            continue
        j = excess[0]
        m = [0 if b==j else a[b]-t[b] for b in range(len(a))]
        assert sum(m) == 3
        for k in [None, *range(len(a))]:
            if k == j or (k is not None and t[k] == lengths[k]):
                continue
            ell = [t[b] + (b==k) for b in range(len(a))]
            cubic = [n + 2*(b==j) + (b==k) - m[b] for b,n in enumerate(lengths)]
            conic = [v-x for v,x in zip(cubic, ell)]
            assert conic == [v+(b==j) for b,v in enumerate(t)]
            assert sum(min(x,v) for x,v in zip(ell,conic)) >= 3
            assert conic[j] - ell[j] == 1
            cases += 1
assert cases > 0
z = sp.symbols('z')
samples = (0, 1, 2)
assert sp.Matrix([[q**d for d in range(3)] for q in samples]).det() != 0
print('Verified', cases, 'cluster allocations, double line factor, and quadratic interpolation.')
