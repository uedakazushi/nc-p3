"""Low-degree equations on ternary cones. Modular full-rank certificates only."""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations_with_replacement
from math import comb, prod

from flint import nmod_mat
import sympy as s


P = 65521
I = range(3)
# The divergence equations solve for the three omitted entries.
COORDS = [(i, j, k) for i in I for j, k in combinations_with_replacement(I, 2)
          if not (i == 2 and k == 2)]


def exceptional(a):
    """Restrict D wedge N to X=a*u using the linear equation of the plane."""
    m = nmod_mat(a[:3], P)
    if not m.det():
        return None
    inverse = m.inv()
    normal = nmod_mat([list((-nmod_mat([a[3]], P)*inverse).entries())+[1]], P)
    d = nmod_mat([[(4*j-5)*v for v in row] for j, row in enumerate(a)], P)
    n = nmod_mat([[0, 0, 0]]+a[:3], P)
    dz, nz = normal*d, normal*n
    assert not any((normal*nmod_mat(a, P)).entries())

    def top(matrix):
        return inverse*nmod_mat(matrix.tolist()[:3], P)

    r, t = top(n), top(d)

    def entry(i, j, k):
        return dz[0, j]*r[i, k]-nz[0, j]*t[i, k]

    return [int(entry(i, j, k)+(entry(i, k, j) if j != k else 0))
            for i, j, k in COORDS]


def equal_residues(a, x, y):
    """Curl of the logarithmic form with residues x,y,y,-x-2y."""
    lam = [x, y, y, -x-2*y]
    out = [0]*15
    for i in range(4):
        for j in range(i):
            r, t = [a[h] for h in range(4) if h not in (i, j)]
            for index, (u, b, c) in enumerate(COORDS):
                e, d = (u+1) % 3, (u+2) % 3
                cross = a[i][e]*a[j][d]-a[i][d]*a[j][e]
                out[index] += (lam[j]-lam[i])*cross*(r[b]*t[c]+(r[c]*t[b] if b != c else 0))
    return [v % P for v in out]


def certificate():
    assert s.isprime(P)
    samples = [[], []]
    for i in range(160):
        b = sha256(f"plane-{i}".encode("ascii")).digest()
        a = [list(b[j:j+3]) for j in range(0, 12, 3)]
        f = exceptional(a)
        if f is not None:
            samples[0].append(f)
        samples[1].append(equal_residues(a, b[12], b[13]))
    blocks = defaultdict(list)
    for c in combinations_with_replacement(range(15), 4):
        wt = tuple(sum((COORDS[a][1] == i)+(COORDS[a][2] == i)-(COORDS[a][0] == i)
                       for a in c) for i in I)
        blocks[wt].append(c)
    for name, data in zip(["E", "equal residues"], samples):
        total = 0
        for cols in blocks.values():
            rows = [[prod(pt[a] for a in c) % P for c in cols] for pt in data]
            rank = nmod_mat(rows, P).rank()
            assert rank == len(cols)
            total += rank
        assert total == comb(18, 4)
        print(name, len(data), len(blocks), max(map(len, blocks.values())), total)


def witnesses():
    u = t, x, y = s.symbols("t x y")

    def theta(f):
        a, b, c = [f.jacobian(u).diff(i) for i in u]
        return s.trace(a*(b*c-c*b))

    def field(h):
        return s.Matrix([0, h.diff(y), -h.diff(x)])

    assert theta(field(x**3+t*x*y)) == 0
    assert theta(field(x**3+y**3+t*x*y)) == 72
    assert theta(s.Matrix([y*y, t*t, x*x])) == -8
    f = s.Matrix(u).cross(s.Matrix([0, x, 2*y]))
    assert f == s.Matrix([x*y, -2*t*y, t*x])
    print("QQ: cubic witnesses and independent components of a pencil")


if __name__ == "__main__":
    assert __debug__
    certificate()
    witnesses()
