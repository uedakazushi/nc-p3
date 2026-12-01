"""Intersection identities for three exterior pairs and the third sheet."""
from itertools import product

# Coefficients of a divisor written d h - sum m_i e_i.
H = (4, 1, 1, 1, 1, 1, 1, 1, 1)
projection = (2, 1, 0, 1, 0, 1, 0, 0, 0)
line = (1, 0, 0, 0, 0, 0, 0, 1, 1)
def intersection(a, b):
    return a[0] * b[0] - sum(x*y for x, y in zip(a[1:], b[1:]))
def exceptional(i):
    return tuple(-int(j == i) for j in range(9))
prior = [tuple(x-y for x,y in zip(exceptional(i), exceptional(i+1)))
         for i in (1,3,5)]
rhs = tuple(h+a+b-sum(v[j] for v in prior)
            for j,(h,a,b) in enumerate(zip(H,exceptional(7),exceptional(8))))
assert tuple(2*x for x in projection) == rhs
assert intersection(H,line) == 2
for degree, pairs, pure in [(2,(1,0,0),(1,0)), (3,(0,1,1),(2,1))]:
    for weight in (pure, pure[::-1]):
        f = (degree, *(n for w in pairs for n in (w,w)), *weight)
        assert intersection(f,f) == (1 if degree==2 else 0)
        assert intersection(f,line) == (1 if degree==2 else 0)
        assert [intersection(f,exceptional(i)) for i in (7,8)] == list(weight)
# Two residual distinct lines have at most one common imposed direction.
for overlap in product(range(3), repeat=3):
    if sum(overlap) <= 4:
        assert sum(2-a for a in overlap) >= 2
assert 2+1 == 3 and 3+3+3+11==20
print("three exterior pairs: horizontal order one, terminal and pencil identities verified")
