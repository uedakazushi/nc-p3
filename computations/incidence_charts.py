"""Rational families of six relations from the incidence table.

Each Chart contains a first edge with a rational specialization. The pairing
is unused. Presentation is an ordinary graded one, with all four edges equal.
For a positive-dimensional parameter space, the chosen point is used to
compute a differential. Exact support is asserted for the general point.
"""
from __future__ import annotations

from itertools import combinations, combinations_with_replacement

import sympy as sp

from component_charts import X, CYCLES, Chart, bracket, frame_columns, sym
from indexed_comparison import primitive
from verify_septic_bielliptic_forms import intersections


t, x, y, z = X
a, b, c = sp.symbols('a b c')


def chart(name, cols, base=None):
    return Chart(name, base or {}, sp.Matrix.hstack(*cols), None)


def window(edge):
    """Compute the line of degree-four overlaps with constant relations."""
    if edge.shape != (16, 6) or not all(u.is_Rational for u in edge):
        raise ValueError('Expected six rational columns in dimension sixteen')
    columns = [list(primitive(col)) for col in edge.columnspace()]
    if len(columns) != 6:
        raise ValueError('Expected independent relations')
    cubic = intersections(columns, columns, 2)
    if len(cubic) != 4:
        raise ValueError('Unexpected cubic overlap')
    quartic = intersections(cubic, cubic, 3)
    if len(quartic) != 1:
        raise ValueError('Unexpected quartic overlap')
    return sp.Matrix(16, 16, primitive(sp.Matrix(quartic[0])))


def _quantum(name, first, second, value, base):
    rel = [bracket(0, 1), bracket(0, 2, first), bracket(0, 3, 1/first),
           bracket(1, 2, second), bracket(1, 3, 1/second),
           bracket(2, 3, first*second)-sym(value)]
    return chart(name, rel, base)


def _central(name, h, base=None):
    rel = [bracket(0, i) for i in range(1, 4)]
    rel += [bracket(j, k)-sym(h.diff(X[i])) for i, j, k in CYCLES]
    return chart(name, rel, base)


def _plane(name, p, q, base=None):
    # At t=1, alpha_f = p dy - q dx. Invert the contraction using div(f)=0.
    s = sp.expand((p.diff(x)+q.diff(y))/4)
    f = [sp.cancel(t*t*e.subs({x: x/t, y: y/t}, simultaneous=True))
         for e in (s, x*s-p, y*s-q)]
    assert sp.expand(sum(u.diff(v) for u, v in zip(f, X[:3], strict=True))) == 0
    assert all(sp.Poly(u, *X).total_degree() <= 2 for u in f)
    rel = [bracket(i, j) for i, j in combinations(range(3), 2)]
    rel += [bracket(3, i)-sym(fi) for i, fi in enumerate(f)]
    return chart(name, rel, base)


def _log(name, forms, weights, base):
    total = sp.prod(forms)

    def coord(v):
        return sp.expand(sum(w*sp.cancel(total/g)*g.diff(v)
                             for g, w in zip(forms, weights, strict=True)))

    assert sp.expand(sum(u*coord(u) for u in (t, x, y))) == 0
    return _plane(name, coord(y).subs(t, 1), -coord(x).subs(t, 1), base)


def _exceptional(i):
    d = (-5*t, -x, 3*y, 7*z)
    n = [0]+[v if str(k) in i else 0 for k, v in enumerate(X[:3], 1)]
    rel = []
    for j, k in combinations(range(4), 2):
        extra = -35*x*x/3 if i == '23' and (j, k) == (2, 3) else 0
        rel.append(bracket(j, k)-sym(d[j]*n[k]-d[k]*n[j]+extra))
    return chart('R'+i, rel)


def polynomial():
    """The 32 non-singleton pieces whose labels involve only L,Q,N,P,S,E."""
    yield _quantum('LQ', a, b, sp.S.Zero, {a: 2, b: 3})
    yield _quantum('LQN', a, -1/a, sp.S.Zero, {a: 2})
    yield _quantum('QN', a, -1/a, t*t+x*x, {a: 2})

    vals = (2, -1, 3, 5, 4, 6, -2, 1, 7, 3)
    v = sp.symbols('v:10')
    for name, vs in [('QP', X), ('QPS', X[:3])]:
        terms = [u*w for u, w in combinations_with_replacement(vs, 2)]
        quad = sum(u*m for u, m in zip(v, terms))
        yield _central(name, x*quad, dict(zip(v[:len(terms)], vals)))
    yield _central('LQP', a*x*y*z, {a: 1})
    yield _central('LQPS', x*y*(x+y+t))
    yield _central('PS', x**3+y**3+a*t*x*y+b*t*t*x+c*t*t*y, {a: 2, b: 3, c: 5})
    yield _central('Z', t*(x*x+y*y+z*z)/2)
    yield _central('LQNPE', t*(x*x+y*y)/2+t*t*z)
    yield _central('LQPE', x**3+t*x*y+t*t*z)
    yield _central('LQPSE', x**3+t*x*y)
    yield _central('U2', x**3+t*t*y)
    yield _central('LQNPSE', t*x*y)
    yield _central('low', t*t*y-t*x*x/2)

    forms = [t, x, y, t+x+y]
    yield _log('LS', forms, [a, b, 1, -1-a-b], {a: 2, b: 5})
    yield _log('LQS', forms, [a, 1, 1, -2-a], {a: 3})
    yield _log('QS', [t, x, t*t+x*x+y*y+b*t*x], [a, -a-2, 1], {a: 3, b: 4})
    g, h = t*t+x*x+y*y, 2*t*t+3*x*x+5*y*y
    yield _plane('LQNS', (h*g.diff(y)-g*h.diff(y)).subs(t, 1),
                 (g*h.diff(x)-h*g.diff(x)).subs(t, 1))
    yield _plane('SE', a+3*x-x*y, a*x+2*y+2*x**2-2*y**2, {a: 1})
    for i, params in [('13', [(1, 1), (0, 1), (0, 0)]),
                      ('12', [(1, 1), (1, 0), (0, 0)]),
                      ('23', [(1, 1), (0, 1)])]:
        yield _exceptional(i)
        for prefix, (l, m) in zip('TKD', params):
            p, q = {'13': (l+3*m*x-x*y, 2*m*y-2*y**2),
                    '12': (l+m*y-x**2, -3*x*y),
                    '23': (-x*y, l*x+m*x**2-2*y**2)}[i]
            yield _plane(prefix+i, p, q)
    yield _plane('D*', 2*x, 3*y)


def transverse(family):
    """Freeze redundant directions at the base point, keeping all frame pivots."""
    dual, frames = frame_columns(family)
    matrix = frames.copy()
    for u in family.base:
        derivative = family.relations.diff(u).subs(family.base)
        matrix = matrix.row_join((dual*derivative).reshape(60, 1))
    pivots = set(matrix.rref()[1])
    base, fixed = {}, {}
    for k, (u, value) in enumerate(family.base.items(), 32):
        (base if k in pivots else fixed)[u] = value
    return Chart(family.name, base, family.relations.subs(fixed), None)
