"""Four projections of one elliptic graph, including order four.

Compare research/pencil_check.py over its finite field. Independently
construct an ordered rational edge of geometric period one and QQ period two.
"""
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import pencil_check as pc


def key(v):
    d = next(x for x in v if x)
    return tuple(x*pow(d, -1, pc.p) % pc.p for x in v)


def reduce_row(v, pivots):
    for i, b in pivots.items():
        c = v[i]
        v = [(x-c*y) % pc.p for x, y in zip(v, b)]
    return v


def first_pencil():
    # Quadrics containing all secants of the prescribed sum. At a branch
    # point their singular vertex is the common point of those secants.
    pairs = list(combinations_with_replacement(range(4), 2))

    def chord(a, b):
        x, y = pc.value(a), pc.value(b)
        return [(x[i]*y[j]+x[j]*y[i]) % pc.p for i, j in pairs]

    rows = [chord(a, a) for a in pc.points[1:]]
    piv = pc.basis(rows)
    free = [i for i in range(10) if i not in piv]
    assert len(free) == 2
    result = {}
    for z in pc.points:
        chords = [chord(a, b) for a, b in pc.pairs(lambda a: pc.add(z, pc.neg(a)))]
        q, = pc.kernel(rows+chords)
        qmat = [[(1+(i == j))*q[pairs.index(tuple(sorted((i, j))))] % pc.p
                 for j in range(4)] for i in range(4)]
        if z == pc.neg(z):
            v, = pc.kernel(qmat)
            assert key(v) == key(pc.vertex(z))
        else:
            assert len(pc.basis(qmat)) == 4
        result[z] = key([q[i] for i in free])
    return result


def square(x):
    u, v = x
    return [u*u, u*v, v*v]


def coefficient_rank(left, right):
    pts = [(left[z], right[z]) for z in pc.points]
    assert len(set(pts)) == 40
    v, = pc.kernel([pc.tensor(square(a), square(b)) for a, b in pts])
    mat = [v[i:i+3] for i in (0, 3, 6)]
    x, y = sp.symbols('x y')
    for rows in (mat, list(zip(*mat))):
        a, b, c = [sum(u*w for u, w in zip(r, square((x, y)))) for r in rows]
        h = sp.Poly(b*b-4*a*c, x, y, modulus=pc.p)
        assert h.total_degree() == 4
        # Test the discriminant in both charts, including infinity.
        for t in (x, y):
            f = h.eval(t, 1)
            assert f.gcd(f.diff()).degree() == 0
    return len(pc.basis(mat))


def check_diagonal(e, rows):
    # At t=0 the graph itself, after identifying its two frames, is the diagonal.
    eq = [pc.tensor(v, pc.value(a)) for a, b in pc.pairs(lambda a: pc.add(a, e))
          for v in pc.kernel([pc.value(b)])]
    g, = pc.kernel(eq)
    m = [g[j:j+4] for j in range(0, 16, 4)]
    assert len(pc.basis(m)) == 4
    for v in rows:
        def entry(i, j):
            return sum(v[4*i+n]*m[n][j] for n in range(4))
        assert all((entry(i, j)+entry(j, i)) % pc.p == 0 for i, j in product(range(4), repeat=2))


def compare_projections(e, left):
    add, neg = pc.add, pc.neg
    graph = [pc.tensor(pc.value(a), pc.value(b)) for a, b in pc.pairs(lambda a: add(a, e))]
    k = pc.kernel(graph)
    assert len(k) == 8
    vertices = {z: pc.vertex(z) for z in pc.points if z == neg(z)}
    pairs = {}
    for z in pc.points:
        u = add(z, e)
        rows = [pc.tensor(pc.value(a), pc.value(b))
                for a, b in pc.pairs(lambda a: add(u, neg(a)))]
        pairs[z] = pc.kernel(graph+rows)
        assert len(pairs[z]) == 4
    joint = graph[:]
    ranks = []
    for d in vertices:
        t = add(add(e, e), d)
        conditions = [pc.tensor(x, vertices[add(z, d)]) for z, x in vertices.items()]
        joint.extend(conditions)
        r = pc.kernel(graph+conditions)
        assert len(r) == 6
        if t is None:
            check_diagonal(e, r)
        piv = pc.basis(r)
        target = pc.basis([reduce_row(v, piv) for v in k])
        assert len(target) == 2
        projection = {}
        for z, f in pairs.items():
            line, = pc.basis([reduce_row(v, piv) for v in f]).values()
            projection[z] = key([line[i] for i in target])
        for z, w in product(pc.points, repeat=2):
            assert (projection[z] == projection[w]) == (z == w or w == neg(add(z, t)))
        if t is not None:
            rank = coefficient_rank(left, projection)
            assert rank == (2 if t == neg(t) else 3)
            ranks.append(rank)
    assert len(pc.basis(joint)) == 16
    return ranks


# E: y^2 = x^3 + 4x. L has divisor 4[o], M has divisor 3[o]+[(0,0)].
O2 = (sp.S.Zero, sp.S.Zero)
B = (2*sp.I, sp.S.Zero)
T = (sp.Integer(2), sp.Integer(4))


def neg_point(q):
    if q is None:
        return None
    return q[0], -q[1]


def add_point(p, q):
    if p is None:
        return q
    if q is None:
        return p
    if p == neg_point(q):
        return None
    x, y = p
    u, v = q
    m = (v-y)/(u-x) if p != q else (3*x*x+4)/(2*y)
    w = sp.expand(m*m-x-u)
    return w, sp.expand(m*(x-w)-y)


def coordinates(p, right):
    x, y = p
    return sp.Matrix([1, x, y, y/x if right else x*x])


def rational_vertex(z, right):
    # Two distinct chords determine the vertex. The points used to construct
    # the chords need not be rational.
    eq = []
    for x in map(sp.Integer, (1, 3)):
        a = x, sp.sqrt(x**3+4*x)
        b = add_point(z, neg_point(a))
        m = sp.Matrix.hstack(coordinates(a, right), coordinates(b, right)).expand()
        assert m.rank() == 2
        eq.extend(m.T.nullspace())
    v, = sp.Matrix.hstack(*eq).T.nullspace()
    return v.applyfunc(sp.simplify)


def graph_matrix():
    x, y = sp.symbols('x y')
    values = sp.kronecker_product(*[coordinates((x, y), d) for d in (False, True)])
    polys = [sp.Poly(sp.rem((v*x).expand(), y*y-x**3-4*x, y), x, y) for v in values]
    terms = sorted({m for p in polys for m in p.monoms()})
    return sp.Matrix([[p.coeff_monomial(m) for p in polys] for m in terms])


def rational_edge(t=T):
    assert add_point(t, t) == O2
    data = graph_matrix()
    assert data.rank() == 8
    for z in (None, O2, B, (-2*sp.I, sp.S.Zero)):
        a, b = rational_vertex(z, False), rational_vertex(add_point(z, neg_point(t)), True)
        data = data.col_join(sp.kronecker_product(a, b).T)
    rows = sp.Matrix.hstack(*data.nullspace()).T
    assert rows.shape == (6, 16) and all(x.is_Rational for x in rows)
    return rows


def rational_check():
    from edge_comparison import Edge
    points = [(x, y) for x, y in product(range(3), repeat=2) if (y*y-x**3-4*x) % 3 == 0]
    assert len(points)+1 == 4 and (0, 0) in points and (-16*4*4**3) % 3
    r = rational_edge()
    a = Edge(r)
    assert not a.finite and a.dimension == 30 and a.degree == 1
    print('QQ edge: geometric AS, orbit dimension 30, residue degree 1')
    print('Good reduction: four points over F3, 2t remains nonzero')


def main():
    assert __debug__
    left = first_pencil()
    for z, w in product(pc.points, repeat=2):
        assert (left[z] == left[w]) == (w == z or w == pc.neg(z))
    for e in (pc.e, (23, 22)):
        ranks = compare_projections(e, left)
        assert ranks == ([3]*4 if e == pc.e else [2]*3)
        print('F53, e', e, 'ranks', ranks, flush=True)
    rational_check()


if __name__ == '__main__':
    main()
