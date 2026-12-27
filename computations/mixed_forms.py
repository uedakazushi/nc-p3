"""All ordinary dS forms on the harmonic six-line component H_6 over QQ.

Use a rational matrix with 16 rows for words in the order (x,Y,X,z) and
six columns for relations. The inverse accepts any common basis on both
letters. See sections/mixed_forms.tex.
"""
from __future__ import annotations

from dataclasses import dataclass

import sympy as sp

from component_charts import word
from split_inverse import Outside, _lie


def _rational(x):
    x = sp.sympify(x, strict=True)
    if not x.is_Rational:
        raise ValueError('Expected an exact rational')
    return x


@dataclass(frozen=True)
class Diagonal:
    q: sp.Rational
    lam: sp.Rational = sp.S.One
    mu: sp.Rational = sp.S.One
    a: sp.Rational = sp.S.One
    b: sp.Rational = sp.S.Zero

    def __post_init__(self):
        for name in ('q', 'lam', 'mu', 'a', 'b'):
            object.__setattr__(self, name, _rational(getattr(self, name)))
        if not self.q*self.lam*self.mu*self.norm:
            raise ValueError('Expected nonzero q, lambda, mu and norm')

    @property
    def norm(self):
        """A representative of chi, not reduced modulo squares."""
        return self.b**2-self.q*self.a**2

    @property
    def m(self):
        return -self.q-1/self.q

    @property
    def triple(self):
        return self.q, self.lam, self.mu

    def edge(self):
        return relations(*self.triple, self.a, self.b)


def relations(q, lam, mu, a, b):
    return sp.Matrix.hstack(
        lam*word(0, 1)-word(2, 0), q*lam*word(0, 2)-word(1, 0),
        q*lam*word(0, 3)-mu*word(3, 0),
        a*(word(1, 1)+q*word(2, 2))+b*(word(1, 2)+word(2, 1)),
        word(1, 3)-mu*word(3, 1), word(2, 3)-mu*word(3, 2))


def carries(source, target, left, right):
    if any(r.shape != (16, 6) or r.rank() != 6 for r in (source, target)):
        return False
    if any(m.shape != (4, 4) for m in (left, right)):
        return False
    if not left.det() or not right.det():
        return False
    return target.row_join(sp.kronecker_product(left, right)*source).rank() == 6


def _adapt(edge, frame):
    inv = frame.inv()
    r = sp.kronecker_product(inv, inv)*edge
    rows = [5, 6, 9, 10]
    pivot = next((j for j in rows if any(r[j, :])), None)
    if pivot is None:
        return None
    proj = r[[1, 2, 3, pivot, 7, 11], :]
    if not proj.det():
        return None
    r = r*proj.inv()
    p, mu = -r[12, 2], -r[13, 4]
    if not p*mu:
        return None
    rt = -mu*r[[4, 8], :2]/p
    q = -rt.det()
    if not q or rt.trace():
        return None
    for y in (sp.Matrix([1, 0]), sp.Matrix([0, 1]), sp.Matrix([1, 1])):
        mids = y.row_join(rt*y/q)
        if mids.det():
            break
    else:
        return None
    n = mids.inv()*r[rows, 3].reshape(2, 2)*mids.inv().T
    if not n[0, 1]**2-q*n[0, 0]**2:
        return None
    model = Diagonal(q, mu/(q*p), mu, n[0, 0], n[0, 1])
    frame = frame*sp.diag(1, mids, 1)
    if carries(model.edge(), edge, frame, frame):
        return model, frame
    return None


def identify(edge):
    """Recognize a dS-form. Return the model and a matrix from it to the input."""
    lie = _lie(edge)
    if len(lie) != 2 or any(x != y for x, y in lie):
        raise Outside('Expected a diagonal two-dimensional infinitesimal stabilizer')
    for j in range(4):
        direction = lie[0][0]+j*lie[1][0]
        roots = direction.eigenvals()
        if sorted(roots.values()) != [1, 1, 2] or not all(x.is_Rational for x in roots):
            continue
        lines = [x for x in roots if roots[x] == 1]
        mid = next(x for x in roots if roots[x] == 2)
        space = {x: (direction-x*sp.eye(4)).nullspace() for x in roots}
        if len(space[mid]) != 2 or any(len(space[x]) != 1 for x in lines):
            continue
        for x, z in (lines, lines[::-1]):
            frame = sp.Matrix.hstack(*space[x], *space[mid], *space[z])
            value = _adapt(edge, frame)
            if value is not None:
                return value
        break
    raise Outside('No ordinary dS presentation over QQ')


def _pure(q, a, b, target):
    """Map b+v*a to the target up to a scalar by multiplying by a square."""
    norm = b*b-q*a*a
    root = sp.sqrt(target.norm/norm)
    if not root.is_Rational:
        return None
    c = (target.b*b-q*target.a*a)/norm
    e = (target.a*b-target.b*a)/norm
    if not e:
        return sp.eye(4)
    c += root
    return sp.diag(1, sp.Matrix([[c, e], [q*e, c]]), 1)


def compare(source, target, *, indexed=False):
    """Return a pair of invertible rational matrices or None. Default is graded."""
    x, y = source, target
    if not indexed and x.triple != y.triple:
        return None
    possibilities = []
    if x.q == y.q:
        possibilities.append((sp.eye(4), sp.diag(x.lam, 1, 1, x.mu), x.a, x.b))
    if indexed and x.q*y.q == 1:
        reverse = sp.eye(4)[:, ::-1]
        rt = sp.Matrix([[0, 1], [y.q, 0]])
        possibilities.append((reverse, sp.diag(x.mu, rt, x.lam)*reverse, x.b, x.a))
    for left, right, a, b in possibilities:
        matrix = _pure(y.q, a, b, y)
        if matrix is None:
            continue
        left = matrix*left
        right = sp.diag(1/y.lam, 1, 1, 1/y.mu)*matrix*right
        assert indexed or left == right
        assert carries(x.edge(), y.edge(), left, right)
        return left, right
    return None
