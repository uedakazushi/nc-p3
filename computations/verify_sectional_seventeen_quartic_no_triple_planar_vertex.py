"""Enumerate all sextic line budgets after proving that double kernel centers lie on L."""
from functools import lru_cache
from verify_sectional_seventeen_quartic_smooth_sextic_tangent import fill


def admits_repeated_line(profile):
    @lru_cache(None)
    def assign(index, b_input, l_input, b_kernel, l_kernel, used_intersection):
        if index == len(profile):
            return (b_input, l_input, b_kernel, l_kernel) == (0, 0, 0, 0)
        m, n = profile[index]
        for b, l in ((0, 0), (0, 1), (1, 0), (1, 1)):
            if (n == 2 and not l) or (b and l and used_intersection):
                continue
            remaining = b_input-b*m, l_input-l*m, b_kernel-b*n, l_kernel-l*n
            if min(remaining) >= 0 and assign(index+1, *remaining, used_intersection or (b and l)):
                return True
        return False

    return assign(0, 5, 6, 4, 4, False)


single = set()
double = []
for p in fill(0, 28, 12, 17):
    g = 10 - sum(m*(m-1)//2 for m, n in p)
    if not 0 <= g <= 4 or not admits_repeated_line(p):
        continue
    heavy = tuple(m for m, n in p if n == 2)
    if len(heavy) == 2:
        double.append((g, heavy))
        assert any(m % 2 for m in heavy) or sum(heavy)//2 > 4-g
    else:
        assert len(heavy) == 1
        single.add((g,tuple(10*m+n for m,n in p)))
assert sorted(double) == [(2,(2,4)), (2,(3,3)), (3,(2,3)), (3,(3,3))]
assert single == {
    (3,(1,)+(11,)*3+(21,)*4+(32,)),
    (3,(10,)+(11,)*7+(21,42)),
    (3,(11,)*6+(21,31,32)),
    (4,(10,10)+(11,)*5+(21,)*3+(32,)),
    (4,(10,)+(11,)*3+(21,)*5+(22,)),
}
print("PASS: exactly nine repeated-line profiles; all two-heavy candidates fail parity or normalization defect")
