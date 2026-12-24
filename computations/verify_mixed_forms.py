"""Verify both root labels, all mixed edge identities, and the rational inverse."""
from itertools import product

import sympy as sp

from component_charts import word
from finite_rank_recognition import recognize
from incidence_charts import window
from mixed_forms import Diagonal, carries, compare, identify, relations
from split_inverse import analyze

kron = sp.kronecker_product


def equal(x, y):
    assert (x-y).applyfunc(sp.cancel).is_zero_matrix


def symbolic():
    v, l, m, a, b, c, e = sp.symbols('v lambda mu A B c e', nonzero=True)
    q = v*v
    old = sp.Matrix.hstack(
        word(0, 1)-word(1, 0), word(0, 2)+word(2, 0),
        word(0, 3)-word(3, 0)/v, word(1, 1)+word(2, 2),
        word(1, 3)-word(3, 1), word(2, 3)-word(3, 2))
    basis = sp.diag(1, sp.Matrix([[1, 1/v], [1, -1/v]]), 1)
    flip = sp.eye(4)[:, ::-1]
    for sign in [1, -1]:
        if sign == 1:
            u, w = v*l, m
            model, g = relations(q, l, m, 1, 0), basis
        else:
            u, w = l, v*m
            model, g = relations(1/q, q*m, l, 0, 1), basis*flip
        framed = kron(sp.eye(4), sp.diag(1/u, 1, sign, 1/w))*old
        target = kron(g, g)*model
        # Pivot set has monomial determinant. The comparison is valid at v^4=1, too.
        pivots = [1, 2, 3, 5, 7, 11]
        h = (framed[pivots, :].inv()*target[pivots, :]).applyfunc(sp.cancel)
        equal(framed*h, target)
        det = sp.factor(h.det())
        assert det != 0 and len(det.as_ordered_terms()) == 1
        assert all(t.is_number or t in (v, l, m) or (t.is_Pow and t.base in (v, l, m))
                   for t in det.as_ordered_factors())
        print('Sign', sign, 'determinant', det)
    rt = sp.Matrix([[0, 1], [q, 0]])
    middle = c*sp.eye(2)+e*rt
    n = sp.Matrix([[a, b], [b, q*a]])
    aa, bb = (c*c+q*e*e)*a+2*c*e*b, (c*c+q*e*e)*b+2*q*c*e*a
    equal(middle*n*middle.T, sp.Matrix([[aa, bb], [bb, q*aa]]))
    assert sp.expand(bb**2-q*aa**2-middle.det()**2*(b*b-q*a*a)) == 0
    # The two orderings of the same indexed edge.
    z = relations(q, l, m, a, b)
    target = relations(1/q, 1, 1, b, a)
    h = sp.diag(m, sp.Matrix([[0, 1], [1/q, 0]]), l)*flip
    mat = kron(flip, h)*z
    pivot = [1, 2, 3, 7, 11]
    # Compare the pure middle relation separately to avoid choosing a or b nonzero.
    equal(mat[:, 3], target[:, 3])
    cols = [0, 1, 2, 4, 5]
    u = target[:, cols]
    equal(u*u[pivot, :].inv()*mat[pivot, cols], mat[:, cols])


def restore():
    frame = sp.Matrix(4, 4, lambda i, j: (i+1)**j)
    for q in [1, -1, 2, sp.Rational(1, 2), -3, 4]:
        model = Diagonal(q, 3, 5, 1, 3)
        edge = model.edge()
        assert analyze(edge) == (('mixed', model.m), 1)
        assert recognize(window(edge), as_only=True) is True
        for f in (sp.eye(4), frame):
            source = kron(f, f)*edge
            found, g = identify(source)
            assert carries(found.edge(), source, g, g)
            assert found.triple == model.triple
            same = compare(model, found)
            assert same is not None and carries(edge, found.edge(), *same)
        reverse = Diagonal(1/model.q, 7, 11, 3, 1)
        assert compare(model, reverse) is None
        assert compare(model, reverse, indexed=True) is not None
        print('q', q, 'm', model.m, 'norm', model.norm, 'verified', flush=True)


def check_square_classes():
    for q in [1, -1, 2]:
        cases = [Diagonal(q, 1, 1, a, b) for a, b in [(1, 0), (0, 1), (1, 2), (3, 1)]]
        for x, y in product(cases, repeat=2):
            same = sp.sqrt(x.norm/y.norm).is_Rational
            reverse = q*q == 1 and sp.sqrt(-q*x.norm/y.norm).is_Rational
            assert (compare(x, y) is not None) == same
            assert (compare(x, y, indexed=True) is not None) == (same or reverse)


if __name__ == '__main__':
    symbolic()
    check_square_classes()
    restore()
