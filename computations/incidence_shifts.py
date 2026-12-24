"""Rational representatives carrying their least shift, sections/incidence_lifts.tex."""
from __future__ import annotations

import sympy as sp

from component_charts import word
from incidence_lifts import _rational
from indexed_comparison import rotate


def mixed(q):
    """Ordinary edge of the mixed Bell class m = -q - 1/q, in order 0,Y,X,3."""
    q, = _rational(q)
    if q == 0:
        raise ValueError('q must be nonzero')
    return mixed_relations(q)


def mixed_relations(q):
    """Polynomial matrix used also over the rational function field."""
    return sp.Matrix.hstack(
        word(0, 1)-word(2, 0), q*word(0, 2)-word(1, 0),
        q*word(0, 3)-word(3, 0), word(1, 1)+q*word(2, 2),
        word(1, 3)-word(3, 1), word(2, 3)-word(3, 2))


def extra_matrix(b):
    """Second matrix of the two-shift of the extra representative in the rational frame."""
    return sp.Matrix([[-1, -1, 0, b], [1, 1, 0, 0], [0, -1, -1, -1], [0, 0, 1, 1]])


def negative_maps():
    """The first pair of a two-shift in the original negative Gram frame."""
    return sp.eye(4), sp.eye(4)[:, [1, 0, 3, 2]]


def edge_pair(w, period):
    """Bases of the first and shifted relations in the four-window."""
    if w.shape != (16, 16) or period not in (1, 2, 4):
        raise ValueError('Expected a 16 by 16 tensor and shift 1, 2 or 4')
    y = sp.Matrix(16, 16, rotate(tuple(w), period))
    return tuple(sp.Matrix.hstack(*m.columnspace()) for m in (w, y))


def is_shift(w, period, left, right):
    """For an AS four-window, verify the first two maps of a projective shift."""
    if any(m.shape != (4, 4) for m in (left, right)):
        raise ValueError('Expected two four by four matrices')
    if not all(x.is_Rational for m in (w, left, right) for x in m):
        raise ValueError('Expected exact rational entries')
    if not left.det() or not right.det():
        return False
    source, target = edge_pair(w, period)
    if source.cols != 6 or target.cols != 6:
        return False
    return target.row_join(sp.kronecker_product(left, right)*source).rank() == 6
