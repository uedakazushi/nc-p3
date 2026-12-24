"""Check both exchange rows against dPS, and exercise graded reconstruction."""
from itertools import product

import sympy as sp

from component_charts import word
from finite_rank_recognition import recognize
from incidence_charts import window
from mixed_exchange import (I, J, MinusTwo, PlusTwo, compare, identify,
                            minus_relations, plus_relations, reflection)
from mixed_forms import carries
from split_inverse import analyze


def equal(x, y):
    assert (x-y).applyfunc(sp.cancel).is_zero_matrix


def _old(m, d):
    i = sp.I
    if m == -2:
        v, idx, factors = -sp.S.One, [3, 1, 2, 0], (1, 1, -i, 1/d)
    else:
        v, idx, factors = i, [3, 2, 1, 0], (1, 1, i, -1/d)
    g = sp.eye(4)[:, idx]*sp.diag(*factors)
    edge = sp.Matrix.hstack(
        word(0, 1)-word(1, 0), word(0, 2)+word(2, 0),
        word(0, 3)-word(3, 0)/v, word(1, 1)+word(2, 2),
        word(1, 3)-word(3, 1), word(2, 3)-word(3, 2))
    return sp.kronecker_product(sp.eye(4), g.inv())*edge


def _substitute(m, d, new, g):
    old = _old(m, d)
    indices = [1, 2, 0, 5 if m == -2 else 6, 13, 14]
    f = g.inv().applyfunc(sp.cancel)
    target = (sp.kronecker_product(f, f)*new).applyfunc(sp.cancel)
    change = (old[indices, :].inv()*target[indices, :]).applyfunc(sp.cancel)
    equal(old*change, target)
    det = sp.factor(change.det(), extension=sp.I)
    print('m', m, 'determinant', det, flush=True)
    return det


def symbolic():
    p, u, d, w, s = sp.symbols('p u d w s', nonzero=True)
    i = sp.I
    a = reflection(p, u)
    b = a*J
    t = p*p+u*u
    equal(a*a, t*I)
    equal(b*b, t*I)
    equal(a*b, t*J)
    equal(b*a, -t*J)
    equal(a.T*a*a, t*a)
    equal(b.T*a*b, -t*a)
    # Minus two: the old letters in the new coordinates, with c=i*w^2.
    g = sp.Matrix([[1, 0, 0, 1/(p-i*u)], [0, 1, 0, 0], [0, 0, w, 0],
                   [i, 0, 0, -i/(p-i*u)]])
    det = _substitute(-2, t, minus_relations(a, i*w*w), g)
    assert sp.cancel(det+(p-i*u)**3/(8*w**2)) == 0
    # Plus two: the new letters in the old coordinates.
    g = sp.diag(1+i, sp.Matrix([[1, i], [1, -i]]), 1)
    det = _substitute(2, d, plus_relations(d, reflection(1, -1), 1), g.inv())
    assert sp.cancel(det+32*i*(1-i)) == 0
    r = t/2
    m, n = d*a, b/(2*r)
    equal(m*n, d*J)
    equal(n*m, -d*J)
    equal(m*m, 2*r*d*d*I)
    equal(n*n, I/(2*r))
    # A simultaneous similitude acts as claimed on both pure relations.
    k = s*I+w*J
    equal(k.T*(I+J)*k, k.det()*(I+J))
    equal(k.T*k, k.det()*I)


def check():
    cases = [
        MinusTwo(1, 0), MinusTwo(0, 1, -3), MinusTwo(2, -1, 7),
        MinusTwo(-2, 1, 28), MinusTwo(-1, -2, 63),
        PlusTwo(3), PlusTwo(3, 2, 0), PlusTwo(-2, 1, 3),
        PlusTwo(-2, -2, -6), PlusTwo(-2, 9, -3)]
    frame = sp.Matrix(4, 4, lambda i, j: (i+1)**j)
    change = sp.Matrix(6, 6, lambda i, j: (i+1)**j)
    for x in cases:
        edge = x.edge()
        assert recognize(window(edge), as_only=True) is True
        (name, m), delta = analyze(edge)
        assert (name, m) == ('mixed', x.m)
        assert sp.sqrt(delta*(-1 if m == -2 else 1)).is_Rational
        for f in (sp.eye(4), frame):
            data = sp.kronecker_product(f, f)*edge*change
            y, g = identify(data)
            assert carries(y.edge(), data, g, g)
            h = compare(x, y)
            assert h is not None and carries(edge, y.edge(), h, h)
        print('AS and inverse', x, 'order class', delta, flush=True)
    for x, y in product(cases, repeat=2):
        same = (x.m, x.lam) == (y.m, y.lam) and sp.sqrt(x.value/y.value).is_Rational
        assert (compare(x, y) is not None) == same
    print('All graded comparisons verified')


if __name__ == '__main__':
    symbolic()
    check()
