"""Enumerate centered sextic tangent triples and apply input proximity at the common point."""
from functools import lru_cache
from verify_sectional_seventeen_quartic_smooth_sextic_tangent import fill


def line_budgets(others, input_at_q, kernel_at_q):
    @lru_cache(None)
    def assign(index, remaining):
        if index == len(others):
            return not any(remaining)
        m, n = others[index]
        for line in range(-1, 3):
            if line < 0 and n == 2:
                continue
            residual = list(remaining)
            if line >= 0:
                residual[line] -= m
                residual[3+line] -= n
            if min(residual) >= 0 and assign(index+1, tuple(residual)):
                return True
        return False

    budgets = tuple(total-input_at_q for total in (5,6,6)) + (4-kernel_at_q,)*3
    return min(budgets) >= 0 and assign(0, budgets)


candidates = set()
for profile in fill(0, 28, 12, 17):
    genus = 10 - sum(m*(m-1)//2 for m, n in profile)
    if not 0 <= genus <= 4:
        continue
    for m, n in {(0,0), *profile}:
        if n == 0 and m > 0:
            continue
        others = list(profile)
        if n:
            others.remove((m, n))
        heavy = [mm for mm, nn in others if nn == 2]
        if len(heavy) > 1 or (heavy and n != 2):
            continue
        for h in (range(1, m//n+1) if n and m else (0,)):
            if n == 2 and h > 4-genus:
                continue
            if 3*(m-h*n) > sum(max(0, h*nn-mm) for mm,nn in others):
                continue
            if line_budgets(tuple(others), m, n):
                candidates.add((genus, tuple(10*mm+nn for mm,nn in profile), m,n,h))
                assert heavy and heavy[0] > m

assert candidates == {(3,(10,10,11,21,21,21,22,32),2,2,1)}
print("PASS: the only concurrent sextic candidate would increase input multiplicity from two to three")
