"""Seven points and the E7 lattice, independently enumerating disjoint exceptional sets."""
from collections import Counter
from itertools import combinations

import sympy as sp

from plane_geiser import (X, x, y, z, coords, dual, u, from_seven, from_net, from_line,
                          from_conic, branch, geiser, smooth_branch, central,
                          fixed_divisor, divergence_free)

POINTS = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1),
          (1, 2, 3), (1, 3, 2), (1, 4, 5)]


def lattice():
    # v = d*h + sum c_i*e_i.
    def pair(v, w):
        return v[0]*w[0]-sum(a*b for a, b in zip(v[1:], w[1:]))

    def add(*vectors):
        return tuple(map(sum, zip(*vectors)))

    def times(a, v):
        return tuple(a*b for b in v)

    h = (1,)+(0,)*7
    H = (3,)+(-1,)*7
    e = [tuple(int(j == i) for j in range(8)) for i in range(1, 8)]
    lines = e+[add(h, times(-1, a), times(-1, b)) for a, b in combinations(e, 2)]
    lines += [add(H, times(-1, p)) for p in lines]
    assert len(set(lines)) == 56 and all(pair(H, p) == 1 and pair(p, p) == -1 for p in lines)
    disjoint = {i: {j for j, q in enumerate(lines) if pair(p, q) == 0}
                for i, p in enumerate(lines)}

    def cliques(prefix, candidates):
        if len(prefix) == 7:
            yield prefix
            return
        for i in sorted(candidates):
            if len(candidates) < 7-len(prefix):
                return
            candidates.remove(i)
            yield from cliques(prefix+(i,), candidates & disjoint[i])

    choices = set(cliques((), set(range(56))))
    projected = Counter(tuple(sorted(i % 28 for i in seq)) for seq in choices)
    assert len(choices) == 576 and len(projected) == 288 and set(projected.values()) == {2}
    slopes = Counter()
    for seq in choices:
        m = add(H, *(lines[i] for i in seq))
        assert all(a % 3 == 0 for a in m)
        v = tuple(a//3 for a in m)
        assert pair(v, v) == 1 and pair(v, H) == 3
        assert all(pair(v, lines[j]) == 0 for j in seq)
        slopes[v[0]] += 1
    assert [slopes[i] for i in range(1, 9)] == [1, 35, 105, 147, 147, 105, 35, 1]
    roots = [add(a, times(-1, b)) for a, b in zip(e, e[1:])]
    roots.append(add(h, *[times(-1, a) for a in e[:3]]))
    perms = [[lines.index(add(v, times(pair(v, r), r))) for v in lines] for r in roots]
    orbit = {tuple(range(7))}
    todo = list(orbit)
    for seq in todo:
        for p in perms:
            img = tuple(sorted(p[i] for i in seq))
            if img not in orbit:
                orbit.add(img)
                todo.append(img)
    assert orbit == choices
    print('E7 orbit and independent enumeration: 56 curves, 576 disjoint sets, 288 projected sets')


def example():
    f = from_seven(POINTS)
    assert not central(f)
    b4 = branch(f)
    assert smooth_branch(b4)
    for p in POINTS:
        assert X.cross(f).subs(dict(zip(coords, p))) == sp.zeros(3, 1)
        i = next(i for i in range(3) if p[i])
        val = -sum(dual[j]*p[j] for j in range(3) if j != i)/sp.Integer(p[i])
        binary = b4.subs(dual[i], val)
        assert binary.expand() != 0 and all(n % 2 == 0 for _, n in sp.factor_list(binary)[1])
    print('Smooth quartic and seven bitangent restrictions checked')
    g = geiser(f)
    assert all(sp.Poly(p, *coords).total_degree() == 8 for p in g)
    assert not sp.gcd_list(list(g)).free_symbols
    for p in POINTS:
        s = sp.Dummy()
        shifted = dict(zip(coords, sp.Matrix(p)+s*X))
        assert min(v[0] for q in g for v in sp.Poly(q.subs(shifted, simultaneous=True), s).as_dict()) == 3
    for p in [(3, 5, 7), (1, 2, -3), (5, 1, 4)]:
        q = g.subs(dict(zip(coords, p)))
        assert sp.Matrix(p).cross(q) != sp.zeros(3, 1)
        r = g.subs(dict(zip(coords, q)))
        assert r != sp.zeros(3, 1) and sp.Matrix(p).cross(r) == sp.zeros(3, 1)
        line = X.cross(f).subs(dict(zip(coords, p)))
        assert not line.dot(q) and not line.dot(f.subs(dict(zip(coords, q))))
    print('Degree eight, seven triple base points, involution and common tangent at three test points')


def special():
    fat = sp.Matrix([y**2, z**2, 0])
    for f in (fat, sp.Matrix([x**2, y**2, z**2])):
        net = sp.Matrix([[1, 3, 0], [0, 1, 2], [1, 0, 1]])*X.cross(f)
        restored = from_net(net)
        columns = [[sp.Poly(p, *coords).coeff_monomial(q) for p in h
                    for q in (x*x, x*y, x*z, y*y, y*z, z*z)] for h in (restored, divergence_free(f))]
        assert sp.Matrix(columns).rank() == 1
        assert not smooth_branch(branch(f))
    for e, m, expected in ((u**3-u, u**2-1, True), (u**3-u, u, False),
                           (u**3, u**2, True), (u**3, u, False), (u**3, 1, False),
                           (u**2*(u-1), u**2, False), (u*(u-1)*(u-4), u*(u-4), False)):
        field = from_line(e, m)
        assert sp.Poly(fixed_divisor(field), *coords).total_degree() == 1
        assert central(field) == expected
    for q, p, expected in ((x*y, (0, 0, 1), True), (x*y, (0, 1, 0), False),
                           (x**2, (0, 1, 1), True), (x*z-y**2, (1, 0, 0), False)):
        field = from_conic(q, p)
        assert fixed_divisor(field) == sp.Poly(q, *coords).monic().as_expr()
        assert central(field) == expected
    print('Punctual and collinear degenerations, seven fixed lines and four conics checked')


if __name__ == '__main__':
    lattice()
    special()
    example()
