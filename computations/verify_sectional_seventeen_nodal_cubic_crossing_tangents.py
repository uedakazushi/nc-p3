"""Exact checks for the four concurrent singular directions obstruction."""
from itertools import product
from sympy import Matrix, diag, diff, factor, prod, symbols

z, x, y, t = symbols("z x y t")
nodes = (1, 2, 3)
weights = [prod((z-b)/(a-b) for b in nodes if b != a) for a in nodes]
assert all(h.subs(z, 0) != 0 for h in weights)
assert diag(*[h.subs(z, 0) for h in weights]).rank() == 3
# Choose a two-row interpolation with the fourth rank-one value at the origin.
cols = [Matrix(v) for v in ((1,0), (0,1), (1,1))]
block = sum((h*c*v*v.T for h,c,v in zip(weights,(2,1,6),cols)), Matrix.zeros(2))
assert factor(block.det() / (z*(z-1)*(z-2)*(z-3))) == -1
assert block.subs(z,0).rank() == 1 and diff(block.det(),z).subs(z,0) != 0
cubic = diag(x,y,t).det()
assert [diff(cubic,v) for v in (x,y,t)] == [y*t,x*t,x*y]
for pattern in product(range(2), repeat=3):
    assert all(d.subs(dict(zip((x,y,t),pattern))) == 0 for d in (y*t,x*t,x*y)) == (sum(pattern)<=1)
for counts in product(range(4),repeat=4):
    if sum(counts)+1+8 >= 20:
        assert counts.count(3) >= 3
    if sum(counts)+1+7 >= 20:
        assert counts == (3,3,3,3)
assert 1+4*2+1+8 < 20
assert all(4-k > 3-k for k in (1,2))
print("Four-line mark counts, interpolation, simple zeros and tangent singular directions verified.")
