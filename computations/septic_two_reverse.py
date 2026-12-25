"""Sixteen disjoint rational curves in the four-section elliptic K3."""
from itertools import combinations

import sympy as sp

from septic_two_kummer import cycle, profiles


def branch_form(bad):
    pieces = profiles(bad)
    blocks = [cycle(4 if 2 in v else 2) for v in pieces]
    offsets, chosen = [], list(range(4))
    n = 4
    for v, block in zip(pieces, blocks):
        offsets.append(n)
        chosen.extend(n+i for i in range(block.rows) if i not in v)
        n += block.rows
    form = sp.diag(-2*sp.eye(4), *blocks)
    for v, start in zip(pieces, offsets):
        for i, j in enumerate(v):
            form[i, start+j] = form[start+j, i] = 1
    return form.extract(chosen, chosen)


def weights():
    # The contraction has trivial canonical class, chi=2-q with q even.
    return [m for m in range(1, 17)
            if m % 4 == 0 and (4-m//4) % 2 == 0 and 4-m//4 <= 2]


def support(h, full):
    total = 8*(2**h-1) + 8*int(full)
    return divmod(total, 2**(h-1))


def possibilities():
    return [(h, full) for h in range(5, 17) for full in (False, True)
            if support(h, full)[1] == 0 and support(h, full)[0] <= 16]


if __name__ == "__main__":
    print(weights(), possibilities())
    for r in range(4):
        for bad in combinations((1, 2, 3), r):
            m = branch_form(bad)
            print(bad, m.shape, sum(m))
