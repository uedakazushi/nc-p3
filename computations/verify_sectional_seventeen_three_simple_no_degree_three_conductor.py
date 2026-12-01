"""Four-centre matched root: boundary profiles and the first jet on a cusp."""
from collections import Counter
from itertools import product

import sympy as sp


def cluster_profiles(remaining_old, remaining_new, first=(1, 0)):
    if not remaining_old:
        if not remaining_new:
            yield ()
        return
    for a in range(1, remaining_old + 1):
        for t in range(min(a, remaining_new) + 1):
            if (a, t) < first:
                continue
            for tail in cluster_profiles(remaining_old-a, remaining_new-t, (a, t)):
                yield ((a, t),) + tail


cases = Counter()
for profile in cluster_profiles(5, 3):
    spans = [range(a+t+1) for a, t in profile]
    for y in product(*spans):
        if sum(y) != 4:
            continue
        c = tuple(yi+t-a for (a, t), yi in zip(profile, y))
        if min(c) < 0:
            continue
        positive = tuple(cj for cj in c if cj)
        assert sum(positive) == 2
        if positive == (2,):
            j = c.index(2)
            assert y[j] >= 2
        else:
            assert positive == (1, 1)
        cases[positive] += 1
assert set(cases) == {(2,), (1, 1)}

# W has arbitrary coefficients depending on x, and is linear in z.
# The input of an ordinary cusp has no first-order term.
t = sp.symbols("t")
j = sp.Matrix(sp.symbols("j:3"))
v = sp.Matrix(sp.symbols("v:3"))
second = sp.Matrix(sp.symbols("s:3"))
row = sp.Matrix(sp.symbols("w:3"))
row_change = sp.Matrix(sp.symbols("h:3"))
scale = sp.symbols("L")
jet = (row + t**2*row_change).dot(j + scale*t*v + t**2*second)
assert sp.expand(jet).coeff(t, 0) == row.dot(j)
assert sp.expand(sp.expand(jet).coeff(t, 1) - scale*row.dot(v)) == 0
print("Four-centre profiles and cusp first-jet identity verified.")
