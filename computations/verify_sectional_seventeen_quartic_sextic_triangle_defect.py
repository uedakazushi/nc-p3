"""Assign sextic base centers to three nonconcurrent tangent lines and check the delta budgets."""
from functools import lru_cache
from verify_sectional_seventeen_quartic_smooth_sextic_tangent import fill


def admits_triangle(profile):
    centers = sorted(profile, key=lambda p: (-p[1], -p[0]))
    if (3, 2) in profile and sum(m < n for m, n in profile) < 2:
        return False
    membership = ((0,0,0), (1,0,0), (0,1,0), (0,0,1), (1,1,0), (1,0,1), (0,1,1))

    @lru_cache(None)
    def place(index, remaining, used_vertices):
        if index == len(centers):
            return not any(remaining)
        m, n = centers[index]
        for mask, flags in enumerate(membership):
            shared = sum(flags) == 2
            vertex = 1 << mask if shared else 0
            if (n == 2 and not shared) or (used_vertices & vertex):
                continue
            contribution = tuple(m*v for v in flags) + tuple(n*v for v in flags)
            residual = tuple(left-cost for left, cost in zip(remaining, contribution))
            if min(residual) >= 0 and place(index+1, residual, used_vertices | vertex):
                return True
        return False

    return place(0, (5,6,6,4,4,4), 0)


survivors = set()
for profile in fill(0, 28, 12, 17):
    genus = 10 - sum(m*(m-1)//2 for m, n in profile)
    if 0 <= genus <= 4 and admits_triangle(profile):
        assert all(m >= n for m, n in profile)
        needed = sum(m//2 for m, n in profile if n == 2)
        assert needed > 4-genus
        survivors.add((genus, tuple(10*m+n for m, n in profile)))
assert survivors == {
    (3, (10,)+(11,)*7+(21,42)),
    (4, (10,)+(11,)*3+(21,)*5+(22,)),
    (2, (10,)+(11,)*3+(21,22,42)),
}
print("PASS: three transverse sextic triangle profiles all exceed the septic delta budget")
