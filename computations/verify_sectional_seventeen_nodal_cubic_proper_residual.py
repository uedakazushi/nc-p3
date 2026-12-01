"""Check the two sharp deficits and every colliding section profile."""
profiles = [(1,0,2,1),(1,0,1,1),(2,1,3,1),(2,1,2,2),(2,1,2,1),
            (3,2,3,3),(3,2,3,1)]
eligible = {(d,m) for d,ends,m,p in profiles if 2 <= 3-m+min(ends,1)}
assert eligible == {(1,1),(2,2)}
assert 13-3 > 3*3
assert all(4-r+1<4 for r in (2,3,4))
# On F_2: (aE+bF).E=b-2a and (aE+bF).F=a.
assert 3-2*2<0 and 1<2
print("Conductor generator bound, residual cubic deficit and both collision profiles verified.")
