"""Tangent multiplicities and Picard profiles at a finite noncoplanar vertex."""

from itertools import product

from verify_sectional_seventeen_genus_three_rank_line_vertices import profiles


root = (0, 1, 2)
end = 5
candidates = [(d, m) for d in (2, 3) for m in profiles(d)]
cases = set()
for (d, b), (e, f) in product(candidates, repeat=2):
    if (d-sum(b[i] for i in root), b[end], e-sum(f[i] for i in root), f[end]) != (0, 1, 1, 0):
        continue
    if d*e-sum(a*c for a, c in zip(b, f)) != 4:
        continue
    assert e == 2
    if d == 2:
        assert not any(a*c for a, c in zip(b, f))
    else:
        zero = b.index(0)
        assert zero not in root and zero != end and f[zero]
    cases.add((d, e))
assert cases == {(2, 2), (3, 2)}

# A conductor lift maps to a single plane containing L; those planes have
# coefficients 1,1, while the third plane, transverse to L, has coefficient 2.
for support in ("node", "cusp"):
    minimum = (1, 1) if support == "node" else (2,)
    allocations = [tuple(zip(slots, weights)) for slots in product(range(2), repeat=len(minimum))
                   for weights in product(range(1, 5), repeat=len(minimum))
                   if all(w >= req for w, req in zip(weights, minimum))
                   and all(sum(w for s, w in zip(slots, weights) if s == i) <= 1 for i in range(2))]
    assert len(allocations) == (2 if support == "node" else 0)
assert 3+2 > 4
print("PASS: single-plane contributions, forced node, disjoint bases and two pencil profiles")
