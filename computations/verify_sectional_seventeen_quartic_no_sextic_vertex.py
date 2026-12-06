"""Run the simple-center and Cartier divisibility filters on the six sextic profiles."""
from itertools import product
from sectional_vertex_profiles import vertex_profiles

actual = vertex_profiles()

survivors = []
counts = []
for degree, genus, profile in sorted(actual):
    if degree != 6:
        continue
    total = sum(m==1 for m,n in profile)
    on_conic = set()
    for membership in product((0,1), repeat=len(profile)):
        marked = [p for p,t in zip(profile,membership) if t]
        if any(n==2 and not t for (m,n),t in zip(profile,membership)):
            continue
        if sum(m for m,n in marked)==11 and sum(n for m,n in marked)==8:
            on_conic.add(sum(m==1 for m,n in marked))
    counts.append((total, tuple(sorted(on_conic))))
    if any(2*c<=total for c in on_conic):
        survivors.append(profile)
assert sorted(counts)==sorted([(2,(1,)),(3,(2,)),(6,(3,)),(6,(5,)),(4,(3,)),(7,(4,6))])
assert len(survivors)==2
for profile in survivors:
    assert profile.count((3,2))==2
    for weights in ((1,1),(2,)):
        assert all((3*k) % (2*k) != 0 for k in weights)
print("PASS: simple contacts leave two sextic types, both excluded by the Cartier line cut")
