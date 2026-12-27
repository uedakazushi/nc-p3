"""Rational indexed forms of the harmonic six-line component H_6 and their one-shift fields.

The input is a 16 by 6 rational first edge, in arbitrary left and right
frames. Return simultaneous certificates on the two degree-one spaces.
"""
from __future__ import annotations

from dataclasses import dataclass

import sympy as sp

from component_charts import word
from mixed_exchange import MinusTwo
from mixed_forms import Diagonal, _pure, _rational, carries, compare as diagonal_compare
from split_inverse import (_build, _dm, _lie, _mixed_data, _mixed_frames, _number,
                           _square, _tensor, require)


def _core(value):
    value = _rational(value)
    if not value:
        raise ValueError('Expected a nonzero square class')
    k = int(value.p*value.q)
    return sp.Integer(sp.ntheory.factor_.core(abs(k), 2) * (1 if k > 0 else -1))


@dataclass(frozen=True)
class Nonsplit:
    m: sp.Rational
    delta: sp.Rational
    a: sp.Rational = sp.S.Zero
    b: sp.Rational = sp.S.One

    def __post_init__(self):
        for name in ('m', 'delta', 'a', 'b'):
            object.__setattr__(self, name, _rational(getattr(self, name)))
        delta = _delta(self.m, self.delta)
        if sp.sqrt(delta).is_Rational:
            raise ValueError('Use Diagonal for a split pair')
        object.__setattr__(self, 'delta', delta)
        if not self.norm:
            raise ValueError('Expected an invertible pure form')

    @property
    def d(self):
        return _d(self.m, self.delta)

    @property
    def norm(self):
        return self.b**2-self.d*self.a**2

    @property
    def step(self):
        c = sp.Matrix([[0, 1], [self.d, 0]])
        if self.m == -2:
            return ((sp.eye(2)+c)+self.delta*(sp.eye(2)-c))/2
        if self.m == 2:
            return c
        return sp.eye(2)+2*c

    def translate(self, index):
        """In a shared rational frame, return the edge at this integer position."""
        if not isinstance(index, int):
            raise TypeError('Expected an integer index')
        b = self.step**(-index)*sp.Matrix([[self.a, self.b], [self.b, self.d*self.a]])
        return Nonsplit(self.m, self.delta, b[0, 0], b[0, 1])

    def two_step(self):
        """A matrix taking each degree-one space to the one two positions ahead."""
        return sp.diag(1, self.step.inv(), 1)

    def edge(self):
        # x=e0+h*e3, z=e0-h*e3 in both frames, h^2=delta.
        t0, t1 = _t(self.m, self.d)
        cols = [word(0, 3)-word(3, 0)]
        for x, t, u in [(0, t0, self.delta*t1), (3, t1, t0)]:
            for j in range(2):
                v = word(x, 1+j)
                for i in range(2):
                    v -= t[i, j]*word(1+i, 0)+u[i, j]*word(1+i, 3)
                cols.append(v)
        pure = self.a*(word(1, 1)+self.d*word(2, 2))+self.b*(word(1, 2)+word(2, 1))
        return sp.Matrix.hstack(*cols, pure)


def _delta(m, delta):
    if m in (-2, 2):
        return _core(delta)
    if not delta or not sp.sqrt((m*m-4)/delta).is_Rational:
        raise ValueError('Ordering field incompatible with m')
    return m*m-4


def _d(m, delta):
    if m == -2:
        return sp.S.One
    if m == 2:
        return -1/delta
    return 1/(2-m)


def _t(m, d):
    c = sp.Matrix([[0, 1], [d, 0]])
    if m == -2:
        return (sp.eye(2)+c)/2, (sp.eye(2)-c)/2
    if m == 2:
        return sp.eye(2), c
    return sp.eye(2)+(2-m)*c/2, c/2


def _bar(k, value):
    """Conjugation in the exact quadratic domain returned by _mixed_frames."""
    coeffs = value.to_list()
    return 2*k.convert(coeffs[-1])-value if coeffs else k.zero


def _rational_matrix(a):
    m = a.to_Matrix()
    assert all(t.is_Rational for t in m)
    return m


def _paired(frame):
    # Use the actual conjugate generator, independently of the other normalization.
    k = frame.domain
    v = frame.to_list()
    return _build(k, 4, 4, lambda i, j: _bar(k, v[i][0]) if j == 1 else v[i][j])


def _pair_columns(frame, scale, h):
    k = frame.domain
    x, z = frame[:, :1].scalarmul(scale), frame[:, 1:2].scalarmul(_bar(k, scale))
    return _rational_matrix((x+z).scalarmul(k.one/2)), _rational_matrix(
        (x-z).scalarmul(k.one/(2*h)))


def _companion(c, d):
    for v in [sp.Matrix([1, 0]), sp.Matrix([0, 1]), sp.Matrix([1, 1])]:
        p = v.row_join(c*v/d)
        if p.det():
            return p
    raise AssertionError('Expected a cyclic vector')


def identify(edge):
    """Return Diagonal or Nonsplit, then the two maps from its model to the input."""
    lie = _lie(edge)
    require(len(lie) == 2, 'Expected two mixed edge directions')
    l, r = _mixed_frames(lie)
    k = l.domain
    if k != sp.QQ:
        l, r = _paired(l), _paired(r)
    adapted = _tensor(l.inv(), r.inv())*_dm(edge, k)
    p, f, g, n0, a = _mixed_data(adapted)
    q = -a.det()
    m = _number(k, -q-k.one/q)
    if k == sp.QQ:
        d = k.to_sympy(q)
        left_pair = l[:, :2].to_Matrix()
        right_pair = r[:, :2].to_Matrix()*sp.diag(k.to_sympy(p*q), 1)
        left = _companion(a.to_Matrix(), d)
        right = g.inv().to_Matrix()*left
    else:
        delta = _delta(m, _square(k))
        if m in (-2, 2):
            h = k.unit*k.convert(sp.sqrt(delta/_square(k)))
        else:
            h = 2*q+k.convert(m)
        assert h**2 == k.convert(delta) and h == -_bar(k, h)
        w = k.one if m == -2 else h if m == 2 else k.one+q
        d = _d(m, delta)
        left = _companion(_rational_matrix(a.scalarmul(k.one/w)), d)
        s = k.one+p if p != -k.one else h
        assert p*_bar(k, s) == s
        left_pair = sp.Matrix.hstack(*_pair_columns(l, k.one, h))
        right_pair = sp.Matrix.hstack(*_pair_columns(r, s, h))
        t0, t1 = _t(m, d)
        tb = _dm(t0, k)-_dm(t1, k).scalarmul(h)
        right = _rational_matrix(g.inv().scalarmul(_bar(k, s))*_dm(left, k)*tb)
    b = left.inv()*_rational_matrix(n0)*right.inv().T
    assert b == b.T and b[1, 1] == d*b[0, 0]
    if k == sp.QQ:
        model = Diagonal(d, 1, 1, b[0, 0], b[0, 1])
    else:
        model = Nonsplit(m, delta, b[0, 0], b[0, 1])

    def basis(frame, pair, mid):
        return sp.Matrix.hstack(pair[:, 0], _rational_matrix(frame[:, 2:])*mid, pair[:, 1])

    maps = basis(l, left_pair, left), basis(r, right_pair, right)
    assert carries(model.edge(), edge, *maps)
    return model, maps


def compare(source, target):
    """Maps between models returned by identify, for indexed isomorphism over QQ."""
    if source.m != target.m or type(source) is not type(target):
        return None
    if isinstance(source, Diagonal):
        return diagonal_compare(source, target, indexed=True)
    if source.delta != target.delta:
        return None
    changes = [(source.a, source.b, sp.eye(4), sp.eye(4))]
    if source.m == -2:
        swap = sp.Matrix([[0, 1], [1, 0]])
        changes.append((source.b, source.a, sp.diag(1, 1, 1, -1), sp.diag(1, swap, -1)))
    for a, b, l, r in changes:
        mid = _pure(source.d, a, b, target)
        if mid is not None:
            pair = mid*l, mid*r
            assert carries(source.edge(), target.edge(), *pair)
            return pair
    return None


def isomorphism(edge, other):
    """Return the first two matrices of a rational indexed isomorphism or None."""
    x, (a, b) = identify(edge)
    y, (c, d) = identify(other)
    maps = compare(x, y)
    if maps is None:
        return None
    result = c*maps[0]*a.inv(), d*maps[1]*b.inv()
    assert carries(edge, other, *result)
    return result


def fields(x):
    """Squarefree radicands of all minimal one-shift extensions, 1 for QQ."""
    if isinstance(x, Diagonal):
        return (1,)
    d = _core(x.delta)
    if x.m != -2:
        return (d,)
    if d == -1:
        return (1,)
    return (-abs(d), abs(d))


def ordinary(edge):
    """Return a graded model with maps to the edge, or None if no rational shift."""
    x, maps = identify(edge)
    if isinstance(x, Diagonal):
        return x, maps
    if (x.m, x.delta) != (-2, -1):
        return None
    y = MinusTwo(1, 0, -x.norm)
    pair = isomorphism(y.edge(), edge)
    assert pair is not None
    return y, pair


def _blocks(u, y):
    order = [0, 2, 3, 1]
    return sp.diag(u, y).extract(order, order)


def _split_model(x):
    """Diagonal graded edge and its two maps to x over QQ(sqrt(delta))."""
    from mixed_forms import relations
    h = sp.sqrt(x.delta)
    q = sp.S.One if x.m == -2 else -sp.S.One if x.m == 2 else (h-x.m)/2
    w = sp.S.One if x.m == -2 else h if x.m == 2 else 1+q
    t0, t1 = _t(x.m, x.d)
    p = sp.diag(w, 1)
    r = ((t0-h*t1).inv()*p).applyfunc(sp.radsimp)
    b = sp.Matrix([[x.a, x.b], [x.b, x.d*x.a]])
    n = (p.inv()*b*r.inv().T).applyfunc(sp.radsimp)
    y = relations(q, 1, 1, n[0, 0], n[0, 1])
    u = sp.Matrix([[1, 1], [h, -h]])
    return y, (_blocks(u, p), _blocks(u*sp.diag(q, 1), r))


def _exchange_model(x):
    """Exchange graded edge and its maps to x over QQ(sqrt(-delta)), m=-2."""
    from mixed_exchange import minus_relations
    assert x.m == -2
    a = sp.sqrt(-x.delta)
    c = (x.a+x.b)/(a*(x.a-x.b))
    p = sp.Matrix([[1, -1], [1, 1]])
    y = minus_relations(sp.diag(1, -1), c)
    l = _blocks(sp.diag(1, -1/a), p)
    r = _blocks(sp.Matrix([[0, 1/a], [-1, 0]]), -sp.diag(a, 1)*p)
    return y, (l.inv(), r.inv())


def shifts(edge):
    """Each minimal field's squarefree radicand maps to (graded edge, (L,R)).

    L,R carry the graded edge to the input. The first one-shift matrix
    on the input is R*L.inv(). Radical entries use exact SymPy expressions.
    """
    x, (l, r) = identify(edge)
    if isinstance(x, Diagonal):
        return {1: (x.edge(), (l, r))}
    result = {}
    for radicand in fields(x):
        y, (a, b) = (_split_model(x) if radicand == _core(x.delta)
                     else _exchange_model(x))
        result[radicand] = y, (l*a, r*b)
    return result
