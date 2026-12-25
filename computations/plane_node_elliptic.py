"""Differentiate the branch cross ratios on the 12 ordered sheets."""
from itertools import combinations
from math import prod
from plane_node_degree import WEIGHTS, fiber
from plane_node_trace import branch_pair


def gradients(ring, u):
    z = ring.gen()
    f = prod(z-x for x in u)
    a, b, c = -f[4], -f[2], -f[0]
    d, e, k = f[5], f[3], f[1]
    x, y, t = a*e-b*d, 2*(a*k-c*d), b*k-c*e
    delta = y*y-4*x*t
    row = []
    for s in u[:4]:
        v = -(f//(z-s))
        da, db, dc = -v[4], -v[2], -v[0]
        dd, de, dk = v[5], v[3], v[1]
        dx = da*e+a*de-db*d-b*dd
        dy = 2*(da*k+a*dk-dc*d-c*dd)
        dt = db*k+b*dk-dc*e-c*de
        row.append((2*y*dy*delta-y*y*(2*y*dy-4*(dx*t+x*dt)))/delta**2)
    # Solve J^t grad_w = grad_u.
    rows = []
    for j, s in enumerate(u[:4]):
        col = []
        for i, r in enumerate(u[:4]):
            value = (sum(-2*h/(r*r-h*h) for h in u if h != r)
                     if i == j else 2*r/(r*r-s*s))
            col.append(WEIGHTS[i]*value)
        rows.append(col+[row[j]])
    for i in range(4):
        j = next(j for j in range(i, 4) if not rows[j][i].is_zero())
        rows[i], rows[j] = rows[j], rows[i]
        rows[i] = [v/rows[i][i] for v in rows[i]]
        for j in range(4):
            if j != i:
                rows[j] = [x-rows[j][i]*y for x, y in zip(rows[j], rows[i])]
    return tuple(v[-1] for v in rows)


def verify():
    ring, points = fiber()
    z = ring.gen()
    sheets = {}
    for u in points:
        x = branch_pair(ring, u)[0]
        assert not (x-1).is_zero()
        grad = gradients(ring, u)
        assert sheets.setdefault(x, grad) == grad
    assert len(sheets) == 12
    pairs = list(combinations(sheets.values(), 2))
    counts = [sum(a[i]*b[j] != a[j]*b[i] for a, b in pairs)
              for i, j in combinations(range(4), 2)]
    assert counts == [66]*6
    j1 = {64*(x+3)**3/(x-1)**2 for x in sheets}
    j2 = {64*(4*x-3)**3/(x-1) for x in sheets}
    assert len(j1 | j2) == 24
    return [int(c) for c in prod(z-x for x in sheets)], counts


if __name__ == "__main__":
    print("branch invariant polynomial, independent pairs per minor", verify())
