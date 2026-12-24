"""Plane involutions, double branch lines and the exceptional intersections."""

from itertools import product

import sympy as sp

from plane_geiser import X, coords, dual, branch, central, fixed_divisor, geiser

x, y, z = coords
a, b, c = dual


def primitive(forms):
    g = sp.Poly(sp.gcd_list(list(forms)), *coords).monic().as_expr()
    return sp.Matrix([sp.div(p, g, *coords)[0] for p in forms]), g


def chord(field):
    """Degree, reduced fixed divisor, and the recovered cubic net."""
    invol, _ = primitive(geiser(field))
    net, fixed = primitive(X.cross(invol))
    assert (net.cross(X.cross(sp.Matrix(field)))).applyfunc(sp.expand).is_zero_matrix
    d = max(sp.Poly(p, *coords).total_degree() for p in invol)
    assert sp.Poly(fixed, *coords).is_sqf
    assert d-sp.Poly(fixed, *coords).total_degree() == 2
    for v in [(1, 2, 3), (-3, 1, 4), (2, -1, 1)]:
        w = invol.subs(dict(zip(coords, v)))
        result = invol.subs(dict(zip(coords, w)))
        assert result.cross(sp.Matrix(v)).is_zero_matrix
    return d, sp.factor(fixed), net


def noncurvilinear(field):
    """All three affine charts. Return the unique point if one exists."""
    net = X.cross(sp.Matrix(field))
    if fixed_divisor(field) != 1:
        return None
    points = set()
    for i, h in enumerate(coords):
        u, v = [t for t in coords if t != h]
        equations = list(net.subs(h, 1))
        equations += list(sp.Matrix(equations).jacobian((u, v)))
        gb = sp.groebner(equations, u, v, domain=sp.QQ)
        if gb.contains(sp.S.One):
            continue
        for U, V in sp.solve_poly_system(gb.polys, u, v):
            p = X.subs({h: 1, u: U, v: V})
            points.add(tuple(p/next(k for k in p if k)))
    assert len(points) <= 1
    return next(iter(points), None)


def normalize(field):
    """The exceptional examples have the unique point on a coordinate axis."""
    p = noncurvilinear(field)
    if p is None:
        return None
    i = p.index(1)
    assert sum(p) == 1
    order = [k for k in range(3) if k != i] + [i]
    w = sp.Matrix(field)[order, :]
    f = w.subs({coords[k]: t for k, t in zip(order, coords)}, simultaneous=True)
    ell = sp.div(f[2], z, z)[0]
    f = (f-X*ell).applyfunc(sp.expand)
    assert not any(t.has(z) for t in f)
    return tuple(f)


def table_entry(triple):
    """Read the row and multipliers for normalized exceptional representatives."""
    A, B, C = map(sp.sympify, triple)
    assert fixed_divisor(triple) == 1 and noncurvilinear(triple) == (0, 0, 1)
    poly = sp.Poly(a*A+b*B+c*C, x, y)
    mat = sp.hessian(poly.as_expr(), (x, y))/2
    assert sp.Poly(c**2*mat.det(), *dual).monic().as_expr() == branch(triple)
    rank = sp.Matrix([[sp.Poly(g, x, y).coeff_monomial(t)
                       for t in (x*x, x*y, y*y)] for g in (A, B, C)]).rank()
    gcd = sp.Poly(sp.gcd(A, B), x, y).monic().as_expr()
    deg = sp.Poly(gcd, x, y).total_degree()
    if deg == 2:
        assert rank == 2
        assert not A and B == x*x   # representatives used below
        return 4, "D=2d"
    pair = [sp.cancel(t/gcd) for t in (A, B)]
    f = (pair[1]/pair[0]).subs(x, 1)
    inf = (pair[0]/pair[1]).subs(y, 1)
    if deg == 1:
        assert rank == 3
        if gcd == x:
            assert inf.subs(x, 0) == 0
            return 3, inf.diff(x).subs(x, 0)
        assert gcd == y and f.subs(y, 0) == 0
        return 3, f.diff(y).subs(y, 0)
    h = sp.Poly((x*B-y*A).subs(x, 1), y)
    roots = sp.roots(h.as_expr(), y)
    assert sum(roots.values()) == h.degree()
    factors = [sp.cancel(f.diff(y).subs(y, r)) for r, k in roots.items() for _ in range(k)]
    factors += [inf.diff(x).subs(x, 0)]*(3-h.degree())
    return 4-rank, tuple(sorted(factors, key=sp.default_sort_key))


def exceptional():
    """The isolated class, all fifteen table entries and both central classes."""
    yield "isolated", (0, z**2-x*x, z**2-3*x*y)
    for i, j in product((0, 1), repeat=2):
        yield f"1{i}{j}", (0, i*z*z+3*j*x*z-x*y, 2*j*y*z-2*y*y)
        yield f"2{i}{j}", (0, i*z*z+j*y*z-x*x, -3*x*y)
        if i or j:
            yield f"3{i}{j}", (0, -x*y, i*x*z+j*x*x-2*y*y)
    yield "4", (0, -x*x, z*z-3*x*y)
    yield "5", (0, 2*x*z, 3*y*z+x*x)
    yield "6", (0, 3*x*z, 2*y*z+x*x)
    yield "7", (0, 2*x*z, 3*y*z)
    yield "U1", (0, x*z, -3*x*x-y*z)
    yield "U2", (0, z*z, -3*x*x)


def check_exceptional():
    # The script's coordinates for the original fields are t,x,y in this order.
    result = {}
    for name, field in exceptional():
        field = tuple(sp.sympify(t).subs({z:x, x:y, y:z}, simultaneous=True) for t in field)
        f = normalize(field)
        if f is not None:
            item = table_entry(f)
            assert central(f) == name.startswith('U')
            result[name] = item
    assert len(result) == len(set(result.values())) == 11
    return result


def check_forms():
    examples = [
        ((x*x, y*y, x*y), x*x*y*y, z/x-z/y, (1/x, -1/y, 0)),
        ((x*x, 2*x*y, y*y), x**4, y*z/x**2-y**3/(3*x**3), (0, 0, 0)),
    ]
    for f, h, rational, residues in examples:
        alpha = X.cross(sp.Matrix(f))
        assert all(sp.cancel(t/h-rational.diff(u)-r) == 0
                   for t, u, r in zip(alpha, coords, residues))
    A, B, C, E, F, G = sp.symbols("A B C E F G")
    q = sp.Matrix([A*x*x+B*x*y+C*y*y, E*x*x+F*x*y+G*y*y])
    S = sp.trace(q.jacobian((x, y)))
    assert sp.solve(sp.Poly(4*q[1]-y*S, x, y).coeffs(), (E, F, B), dict=True) == [
        {E: 0, F: 2*A/3, B: 2*G}
    ]


if __name__ == "__main__":
    check_forms()
    for name, item in check_exceptional().items():
        print(name, item)
    for f in [(y*y, z*z, x*x), (x*x, y*y, x*y), (x*x, y*y, 0),
              (x*x, 2*x*y, y*y), (0, x*x, y*y), (3*x*y, x*x+2*y*y, x*x)]:
        print("degree, fixed divisor:", chord(f)[:2])
