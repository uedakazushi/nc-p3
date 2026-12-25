"""Heights of the four marked sections by orthogonal projection."""
from itertools import combinations

import sympy as sp

from septic_two_kummer import cycle, profiles


def project(bad, d, multiple=1):
    # O,F and the chains after deleting the identity component.
    matrices = [sp.Matrix([[-2, 1], [1, 0]])]
    entries = [0, 1]
    for sections in profiles(bad):
        n = 4 if 2 in sections else 2
        pos = multiple*sections[d] % n
        matrices.append(cycle(n)[1:, 1:])
        entries.extend(int(j == pos) for j in range(1, n))
    height = 2
    for form in matrices:
        v = sp.Matrix(entries[:form.rows])
        del entries[:form.rows]
        height += (v.T*form.inv()*v)[0]
    return height


def bounds(bad):
    for d in (1, 2, 3):
        h = project(bad, d)
        if not h:
            yield 0, None
            continue
        intersections = (4*h-project(bad, d, 2))/2
        yield h, intersections/2


if __name__ == "__main__":
    for r in range(4):
        for bad in combinations((1, 2, 3), r):
            print(bad, list(bounds(bad)))
