"""2026-12-24 v1.1. Exact example for pencil.tex, Python >=3.9, no packages."""
from itertools import product

p = 53
points = [None] + [(x, y) for x, y in product(range(p), repeat=2)
                   if (y*y - x**3 + x) % p == 0]
e = (2, 18)


def neg(a):
    return None if a is None else (a[0], -a[1] % p)


def add(a, b):
    if a is None or b is None:
        return b if a is None else a
    if a == neg(b):
        return None
    x, y = a
    t, u = b
    h = ((u-y)*pow(t-x, -1, p) if x != t else
         (3*x*x-1)*pow(2*y, -1, p)) % p
    r = (h*h-x-t) % p
    return r, (h*(x-r)-y) % p


def basis(rows):
    """RREF indexed by pivot."""
    piv = {}
    for row in rows:
        v = [x % p for x in row]
        for i, w in piv.items():
            if v[i]:
                v = [(a-v[i]*b) % p for a, b in zip(v, w)]
        if not any(v):
            continue
        j = next(i for i, c in enumerate(v) if c)
        v = [x*pow(v[j], -1, p) % p for x in v]
        for i, w in piv.items():
            if w[j]:
                piv[i] = [(a-w[j]*b) % p for a, b in zip(w, v)]
        piv[j] = v
    return piv


def kernel(rows):
    r = basis(rows)
    n = len(rows[0])
    return [[-r[i][j] % p if i in r else int(i == j) for i in range(n)]
            for j in range(n) if j not in r]


def tensor(a, b):
    return [x*y % p for x in a for y in b]


def value(a):
    if a is None:
        return [0, 0, 0, 1]
    x, y = a
    return [1, x, y, x*x % p]


def deriv(a):
    x, y = a
    return [0, 2*y, 3*x*x-1, 4*x*y]


def pairs(f):
    return [(a, f(a)) for a in points[1:] if f(a) is not None]


def vertex(w):
    # The chords with sum w meet in one point.
    rows = []
    for a, b in pairs(lambda x: add(w, neg(x))):
        if a < b:
            rows.extend(kernel([value(a), value(b)]))
    v, = kernel(rows)
    return v


def relations(u):
    pts = pairs(lambda a: add(u, neg(a)))
    rows = [tensor(value(a), value(b)) for a, b in pts]
    F = kernel(graph + rows)
    assert len(F) == 4
    if u != neg(u):
        return F
    # v+h w satisfies the equations at u+h modulo h^2.
    jets = [r + [0]*16 for r in graph] + [[0]*16 + r for r in graph]
    for (a, b), r in zip(pts, rows):
        jets += [r + [0]*16, tensor(value(a), deriv(b)) + r]
    J = kernel(jets)
    assert len(J) == 8
    return [r[16:] for r in J]


def pencil(b, a):
    if a is None:
        return [1, b[0]]
    return [1, (b[1]+a[1])*pow(b[0]-a[0], -1, p) % p]


def block(a, b, c):
    # (a,b,c) in section coordinates, with the last arrow shifted by T_e.
    # This function is used only for the constant ordering of tensor factors.
    return tensor(tensor(a, b), c)


def cubic(z):
    # Compute the multiplication kernels and the first matrix in section coordinates.
    first, last, table = [], [], []
    for a, b in pairs(lambda x: add(x, e)):
        if z and z[0] in (a[0], b[0]):
            continue
        i, j = pencil(a, neg(z)), pencil(a, z)
        k, l = pencil(b, neg(z)), pencil(b, z)
        first.append(block(i, j, k))
        last.append(block(j, k, l))
        scale = 1 if z is None else a[0]-z[0]
        table.append(value(a) + [scale*x % p for x in tensor(i, j)])
    assert len(table) > 8
    U, T = kernel(first), kernel(last)
    assert len(U) == len(T) == 2
    mat = basis(table)
    assert len(mat) == 4
    C = [[mat[i][4+j] for i in range(4)] for j in range(4)]
    if z == neg(z):
        assert len(basis(C)) == 3
        return None, C
    change = [tensor(a, b) for a, b in product(C, repeat=2)]
    rows = []
    for v in ([1, 0], [0, 1]):
        rows += [tensor(r, v) for r in U] + [tensor(v, r) for r in T]
    return basis([[sum(x*y for x, y in zip(r, col)) % p
                   for col in zip(*change)] for r in rows]), C


def det(A):
    d = [(a-b) % p for a, b in zip(tensor(A[0], A[3]), tensor(A[1], A[2]))]
    return [(d[4*i+j] + d[4*j+i]) % p for i in range(4) for j in range(4)]


def factor(A, h, R, other, u, g):
    # Solve AB=BA=lambda*h*I in S_2 without assuming any formula for B.
    rows = []
    for left, right in product(range(2), repeat=2):
        for f in kernel(R):
            for rev in (False, True):
                eq = [0]*17
                for j in range(2):
                    for b in range(4):
                        if rev:
                            eq[4*(2*left+j)+b] = sum(f[4*b+s]*A[2*j+right][s] for s in range(4))
                        else:
                            eq[4*(2*j+right)+b] = sum(f[4*s+b]*A[2*left+j][s] for s in range(4))
                if left == right:
                    eq[-1] = -sum(a*b for a, b in zip(h, f))
                rows.append(eq)
    sol, = kernel(rows)
    assert sol[-1] % p
    B = [sol[i:i+4] for i in range(0, 16, 4)]
    assert any(det(A)) and any(det(B)) and len(basis([det(B), det(other)])) == 1
    assert len(basis([det(A), det(B)])) == (1 if u == neg(u) else 2)

    # Test B*dA + dB*A = g*I in degree 2, where g is transverse to h.
    lifts = []
    for left, right in product(range(2), repeat=2):
        for f in kernel(R):
            eq = [0]*33
            for j, b in product(range(2), range(4)):
                eq[4*(2*j+right)+b] = sum(f[4*s+b]*B[2*left+j][s] for s in range(4))
                eq[16+4*(2*left+j)+b] = sum(f[4*b+s]*A[2*j+right][s] for s in range(4))
            if left == right:
                eq[-1] = -sum(x*y for x, y in zip(g, f))
            lifts.append(eq)
    rank = len(basis([row[:-1] for row in lifts]))
    assert 32-rank == (8 if u == neg(u) else 7)
    assert (len(basis(lifts)) > rank) == (u == neg(u))


def off_diagonal(r, x, y):
    """Coefficients of r(u_i,y) + r(x,u_{i+1}) for two consecutive arrows."""
    return ([sum(r[4*i+j]*y[j] for j in range(4)) for i in range(4)] +
            [sum(r[4*i+j]*x[i] for i in range(4)) for j in range(4)])


def point_windows(R, K, t, length):
    """Upper triangular point actions in finite windows, modulo changes of lifts."""
    counts = [0, 0, 0]
    for a, b in product(points, repeat=2):
        x, y = a, b
        rows = []
        gauge = [[0]*(4*length) for _ in range(length+1)]
        for i in range(length):
            gauge[i][4*i:4*i+4] = value(y)
            gauge[i+1][4*i:4*i+4] = [-c for c in value(x)]
            y = add(y, e)
            if i < length-1:
                block = [off_diagonal(r, value(x), value(y)) for r in R]
                rows.extend([0]*(4*i) + row + [0]*(4*(length-2-i)) for row in block)
            x = add(x, e)
        assert not any(sum(c*d for c, d in zip(r, v)) % p for r in rows for v in gauge)
        lifts = kernel(rows)
        dim = len(lifts) - len(basis(gauge))
        assert dim == int(a == b) + 2*int(add(b, t) == a)
        # On the first pair of arrows test evaluation against the full K.
        # R already vanishes, so this tests the map to (K/R)^*.
        values = [off_diagonal(r, value(a), value(add(b, e))) for r in K]
        evals = [[sum(c*d for c, d in zip(r, v[:8])) for r in values] for v in lifts]
        assert len(basis(evals)) == 2*int(add(b, t) == a)
        counts[dim] += 1
    assert counts == [1520, 40, 40]
    print(f"{length} arrows: counts by quotient dimension {counts}")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O to enable the checks")
    assert e in points and len(points) == 40
    t = add(e, e)
    assert add(t, t) is not None
    graph = [tensor(value(a), value(b)) for a, b in pairs(lambda x: add(x, e))]
    vs = [vertex(w) for w in points if w == neg(w)]
    R = kernel(graph + [tensor(v, v) for v in vs])
    assert len(vs) == 4 and len(kernel(graph)) == 8 and len(R) == 6
    V = [[int(i == j) for i in range(4)] for j in range(4)]
    R3 = [s for r in R for v in V for s in (tensor(v, r), tensor(r, v))]
    assert len(basis(R3)) == 44
    lines = set()
    counts = [0, 0, 0]
    data = {z: cubic(z) for z in points}
    for z in points:
        u = add(z, e)
        F = relations(u)
        J = basis(F + relations(neg(u)))
        assert len(J) == 7 and basis(R + F) == J
        key = tuple(tuple(J[i]) for i in sorted(J))
        lines.add(key)
        h = next(r for r in F if len(basis(R + [r])) == 7)
        brackets = [[(a-b) % p for a, b in zip(tensor(v, h), tensor(h, v))] for v in V]
        assert len(basis(R3 + brackets)) == 44
        C, A = data[z]
        g = next(r for r in kernel(graph) if len(basis(R + [h, r])) == 8)
        factor(A, h, R, data[neg(add(z, t))][1], u, g)
        if u == neg(u):
            assert len(C) == 4 and C == basis(kernel(graph + [
                tensor(value(a), value(b)) for a, b in pairs(lambda x: add(u, neg(x)))]))
            counts[1] += 1
        elif z == neg(z):
            assert C is None
            counts[2] += 1
        else:
            assert C == J
            counts[0] += 1
    assert len(lines) == 22 and counts == [32, 4, 4]
    print(f"F_{p}, e={e}, t={t}: {len(lines)} quotients, {counts} (ordinary, jet, switch)")
    for length in (2, 3, 4):
        point_windows(R, kernel(graph), t, length)
