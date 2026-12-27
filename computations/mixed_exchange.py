"""Exchange-shift graded forms at the two exceptional H_6 parameters in Bell coordinates.

Use exact rational numbers. A presentation maps its ordered basis (X,Y,T,Z)
to any input by the columns of the returned change of basis. See mixed_forms.tex.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

import sympy as sp

from component_charts import word
from mixed_forms import _rational, carries
from split_inverse import Outside, _lie

I = sp.eye(2)
J = sp.Matrix([[0, 1], [-1, 0]])
U = (0, 3)
H = (1, 2)


def reflection(p, u):
    return sp.Matrix([[p, u], [u, -p]])


def _pure(letters, mat):
    return sum((mat[i, j]*word(a, b) for i, a in enumerate(letters)
                for j, b in enumerate(letters)), sp.zeros(16, 1))


def minus_relations(a, c):
    graphs = [word(x, y)-mat[i, 0]*word(y, 0)-mat[i, 1]*word(y, 3)
              for y, mat in zip(H, (a, a*J)) for i, x in enumerate(U)]
    return sp.Matrix.hstack(*graphs, _pure(U, a), _pure(H, sp.diag(1, c)))


def plus_relations(d, a, r):
    graphs = [word(x, y)-mat[i, 0]*word(1, z)-mat[i, 1]*word(2, z)
              for x, z, mat in ((0, 3, d*a), (3, 0, a*J/(2*r)))
              for i, y in enumerate(H)]
    return sp.Matrix.hstack(*graphs, _pure(U, sp.diag(1, 2*d*r)), _pure(H, I+J))


def _check(model, names):
    for name in names:
        object.__setattr__(model, name, _rational(getattr(model, name)))
    if not model.p**2+model.u**2 or not model.value:
        raise ValueError('Expected a nonzero sum of squares and a nonzero parameter')


@dataclass(frozen=True)
class MinusTwo:
    p: sp.Rational
    u: sp.Rational
    c: sp.Rational = sp.S.One
    m = -2

    def __post_init__(self):
        _check(self, ('p', 'u', 'c'))

    @property
    def lam(self):
        return 1/(self.p**2+self.u**2)

    @property
    def value(self):
        return self.c

    def edge(self):
        return minus_relations(reflection(self.p, self.u), self.c)


@dataclass(frozen=True)
class PlusTwo:
    lam: sp.Rational
    p: sp.Rational = sp.S.One
    u: sp.Rational = sp.S.NegativeOne
    m = 2

    def __post_init__(self):
        _check(self, ('p', 'u', 'lam'))
        if not self.lam:
            raise ValueError('Expected a nonzero parameter')

    @property
    def value(self):
        return (self.p**2+self.u**2)/2

    def edge(self):
        return plus_relations(1/self.lam, reflection(self.p, self.u), self.value)


def _intertwine(a, b):
    """Solve P b = a P and PJ=JP for two reflections of equal nonzero square."""
    # a^2=b^2=nI, so nI+ab works except at a=-b over QQ.
    n = (a*a)[0, 0]
    assert a*a == b*b == n*I and n
    p = n*I+a*b
    if not p.det():
        p = J
    assert p*b == a*p and p*J == J*p
    return p


def _basis(u, h):
    return sp.diag(u, h).extract([0, 2, 3, 1], [0, 2, 3, 1])


def compare(source, target):
    """Return a graded isomorphism as a single matrix, or None."""
    if (source.m, source.lam) != (target.m, target.lam):
        return None
    a = reflection(source.p, source.u)
    b = reflection(target.p, target.u)
    s = sp.sqrt(source.value/target.value)
    if not s.is_Rational:
        return None
    if source.m == -2:
        g = _basis(_intertwine(a, b).T, sp.diag(1, 1/s))
    else:
        g = _basis(sp.diag(s, 1), _intertwine(a, s*b).T)
    assert carries(source.edge(), target.edge(), g, g)
    return g


def _graph(edge, frame):
    """Temporarily order by planes X,Z,Y,T. Map U tensor H to H tensor U."""
    inv = frame.inv()
    edge = sp.kronecker_product(inv, inv)*edge
    singles = [0, 1, 4, 5]
    mids = [10, 11, 14, 15]
    a, b = (next((i for i in rows if any(edge[i, :])), None) for rows in (singles, mids))
    if a is None or b is None:
        return None
    proj = edge[[2, 3, 6, 7, a, b], :]
    if not proj.det():
        return None
    edge = edge*proj.inv()
    return -edge[[8, 9, 12, 13], :4], edge[singles, 4].reshape(2, 2), edge[mids, 5].reshape(2, 2)


def _lines(matrix):
    """A nonscalar matrix with two distinct rational eigenvalues."""
    disc = sp.sqrt(matrix.trace()**2-4*matrix.det())
    if disc.is_Rational and disc:
        eigen = [(matrix.trace()+s*disc)/2 for s in (1, -1)]
        return sp.Matrix.hstack(*[(matrix-t*I).nullspace()[0] for t in eigen])
    return None


def _rotate(a):
    if a*a != -I:
        return None
    # Over QQ the first basis vector is always cyclic.
    return I[:1, :].col_join(a[:1, :])


def _decode(edge, frame, minus):
    data = _graph(edge, frame)
    if data is None:
        return None
    g, s, f = data
    if minus:
        a, b = g[:2, [0, 2]].T, g[2:, [1, 3]].T
        d = (a*a)[0, 0]
        if not d*f[0, 0]*f[1, 1] or a*a != d*I or b*b != d*I:
            return None
        p = _rotate(a*b/d)
        if p is None:
            return None
        a = p*a*p.inv()
        model = MinusTwo(a[0, 0], a[0, 1], f[1, 1]/f[0, 0])
        frame = frame*sp.diag(p.T, I)
    else:
        m, n = g[[1, 3], :2].T, g[[0, 2], 2:].T
        if not s[0, 0]*s[1, 1]:
            return None
        d = (m*m)[0, 0]*s[0, 0]/s[1, 1]
        if not d or m*m != d*s[1, 1]/s[0, 0]*I:
            return None
        p = _rotate(m*n/d)
        if p is None:
            return None
        a = p*m*p.inv()/d
        model = PlusTwo(1/d, a[0, 0], a[0, 1])
        frame = frame*sp.diag(I, p.T)
    frame = frame[:, [0, 2, 3, 1]]
    if carries(model.edge(), edge, frame, frame):
        return model, frame
    return None


def _orient(edge, frame):
    data = _graph(edge, frame)
    if data is None:
        return None
    g, s, f = data
    if not s.det()*f.det() or s != s.T:
        return None
    minus = f == f.T
    if minus:
        # Blocks acting on H span both diagonal projections.
        blocks = [g[[i, i+2], 2*j:2*j+2] for i in range(2) for j in range(2)]
        mat = next((b for b in blocks if b != b[0, 0]*I), None)
    else:
        # Blocks acting on U span both off-diagonal matrix units.
        blocks = [g[2*i:2*i+2, [j, j+2]] for i in range(2) for j in range(2)]
        mat = next((a*b-b*a for a, b in combinations(blocks, 2) if a*b != b*a), None)
    lines = _lines(mat) if mat is not None else None
    if lines is None:
        return None
    for q in (lines, lines[:, ::-1]):
        change = sp.diag(I, q) if minus else sp.diag(q, I)
        found = _decode(edge, frame*change, minus)
        if found is not None:
            return found
    return None


def identify(edge):
    """Return an exchange model and a basis taking it to an arbitrary QQ input."""
    pairs = _lie(edge)
    if len(pairs) != 2:
        raise Outside('Expected two independent projective edge directions')
    eq = sp.Matrix.hstack(*[(x-y).reshape(16, 1) for x, y in pairs]).nullspace()
    if len(eq) != 1:
        raise Outside('Expected one projective graded direction')
    a = eq[0][0]*pairs[0][0]+eq[0][1]*pairs[1][0]
    b = sp.sqrt((a*a)[0, 0])
    if b.is_Rational and b and a*a == b**2*sp.eye(4):
        u, h = ((a-s*b*sp.eye(4)).nullspace() for s in (1, -1))
        for x, y in ((u, h), (h, u)):
            found = _orient(edge, sp.Matrix.hstack(*x, *y))
            if found is not None:
                return found
    raise Outside('No exchange presentation over QQ')
