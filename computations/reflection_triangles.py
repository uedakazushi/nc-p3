"""Six ordered points to a web, and the finite lattice data for two triangles.

The first three and last three points give the even theta characteristic.
Each point [s:t] is given by a pair of rational numbers.  All quadratic
forms in the web are matrices in coordinates (x,y,u,v); the common line
has u=v=0.  The code checks all ten rank two forms, not all group actions.
"""

from itertools import combinations, product

import sympy as sp


def plane(points, i):
    """Return the three coordinates, vertices, and squares on the common line."""
    coordinates = sp.Matrix([[t, -s, int(j == 2 and i == 2),
                              int(j == 2 and i == 3)]
                             for j, (s, t) in enumerate(points)])
    basis = sp.eye(4)[:, [0, 1, i]]
    vertices = basis*(coordinates*basis).inv()
    squares = sp.Matrix([[a*a, a*b, b*b] for a, b, _, _ in coordinates.tolist()]).T
    assert coordinates*vertices == sp.eye(3)
    return coordinates, vertices, squares


def web(points):
    """Lift the common matrix entries (xx, xy, yy) and add the fourth form uv."""
    if len(points) != 6:
        raise ValueError('six points required')
    points = [tuple(map(sp.Rational, p)) for p in points]
    if any(a*d-b*c == 0 for (a, b), (c, d) in combinations(points, 2)):
        raise ValueError('the points must be nonzero and pairwise distinct in P1')
    x, a, s = plane(points[:3], 2)
    y, b, t = plane(points[3:], 3)
    forms = []
    for v in sp.eye(3).columnspace():
        m = x.T*sp.diag(*(s.inv()*v))*x + y.T*sp.diag(*(t.inv()*v))*y
        m[:2, :2] /= 2
        forms.append(m)
    forms.append(sp.eye(4)[:, 2]*sp.eye(4)[3, :] + sp.eye(4)[:, 3]*sp.eye(4)[2, :])
    return tuple(forms), a, b


def restriction(forms, line):
    rows = []
    for m in forms:
        z = line.T*m*line
        rows.append([z[0, 0], z[0, 1], z[1, 1]])
    return sp.Matrix(rows)


def verify_web(points):
    forms, a, b = web(points)
    lines = [sp.eye(4)[:, :2]]
    for vertices in (a, b):
        assert all((vertices.T*m*vertices).is_diagonal() for m in forms)
        for v in vertices.columnspace():
            assert sp.Matrix.hstack(*(m*v for m in forms)).rank() == 2
    for i, j in product(range(3), repeat=2):
        assert (a[:, i].T*forms[3]*b[:, j])[0] != 0
        lines.append(a[:, i].row_join(b[:, j]))
    nodes = []
    for line in lines:
        e = sp.Matrix.hstack(*[(m*line).reshape(8, 1) for m in forms])
        p, = e.nullspace()
        q = sum((c*m for c, m in zip(p, forms)), sp.zeros(4))
        assert q.rank() == 2 and q*line == sp.zeros(4, 2)
        assert restriction(forms, line).rank() == 3
        nodes.append(tuple(p))
    assert len(set(nodes)) == 10
    return nodes


def glue():
    """A7 in E7, the cyclic subgroup of order four, and the two wall cosets."""
    weights = [sp.Matrix([1]*i+[0]*(8-i))-sp.ones(8, 1)*sp.Rational(i, 8)
               for i in range(8)]
    norms = [v.dot(v) for v in weights]
    assert all(n == sp.Rational(i*(8-i), 8) for i, n in enumerate(norms))
    x, y, lam = (weights[i] for i in (1, 2, 4))
    assert -2*x.dot(lam) == -1 and 4*x.dot(y) == 3
    assert -2*x.dot(x)-sp.Rational(1, 4) == -2
    assert -2*y.dot(y)-1 == -4
    return [min(norms[i], norms[i+4]) for i in range(4)]


def marks():
    """M has basis g followed by two hyperbolic pairs."""
    m = sp.diag(-2, sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, 1], [1, 0]]))
    g = sp.eye(5)[:, 0]
    found = []
    for bits in product(range(2), repeat=4):
        w = sp.Matrix([0, *bits])
        h = g/4+w/2
        if ((h.T*(2*m)*h)[0]+sp.Rational(1, 4)) % 2:
            continue
        if (w.T*m*w)[0]:
            w[3] *= -1  # lift the word 1111 to a null vector
        assert (w.T*m*w)[0] == 0
        p = sp.eye(5)
        p[:, 0] = g+2*w
        for j in range(1, 5):
            p[:, j] += (m*w)[j]*(g+w)
        assert p.T*m*p == m and abs(p.det()) == 1
        assert all(s.is_integer for s in p*g/4-h)
        found.append(bits)
    return found


def common_marking():
    """Enumerate the six rulings in the complement of the nine-node grid."""
    rows = [7 << (3*i) for i in range(3)]
    cols = [73 << i for i in range(3)]
    grid = {v for v in range(512)
            if all((v & w).bit_count() % 2 == 0 for w in rows+cols)}
    assert len(grid) == 16
    singular = {v for v in grid if v.bit_count() == 4}
    planes = {frozenset((v, w, v ^ w)) for v, w in combinations(singular, 2)
              if v ^ w in singular}
    assert len(planes) == 6
    assert {frozenset(v for v in singular if not v & w)
            for w in rows+cols} == planes
    return len(singular), len(planes)


def attachments():
    """A second even theta is obtained by replacing one point in each triple."""
    choices = {frozenset(t) for t in combinations(range(6), 3) if 0 in t}
    result = set()
    for a, b in product(choices, repeat=2):
        if a == b:
            continue
        if len(a & b) != 2:
            b = frozenset(range(6))-b
        u, = a-b
        v, = b-a
        pair1, pair2 = a & b, frozenset(range(6))-(a | b)
        result.add(frozenset(((pair1, u), (pair2, v))))
    return len(choices), len(result)


if __name__ == '__main__':
    print('Minimum norms', glue())
    print('Marks, singular points and planes', len(marks()), common_marking())
    print('Even thetas and ordered pairs', attachments())
    data = [(1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (5, 1)]
    print('Transverse rank two nodes', len(verify_web(data)))
    variables = sp.Matrix(sp.symbols('x y u v'))
    for form in web(data)[0]:
        print(sp.factor((variables.T*form*variables)[0]))
