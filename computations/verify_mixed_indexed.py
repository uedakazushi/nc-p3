"""Check the nonsplit mixed Bell forms, translation, and the two one-shift fields."""
import sympy as sp

from finite_rank_recognition import recognize
from indexed_comparison import primitive
from mixed_exchange import MinusTwo, PlusTwo
from mixed_forms import Diagonal, carries
from mixed_indexed import (Nonsplit, compare, fields, identify, isomorphism, ordinary,
                           shifts)
from split_inverse import _dm, analyze
from verify_septic_bielliptic_forms import intersections


def equal(x, y):
    assert (x-y).applyfunc(sp.cancel).is_zero_matrix


def symbolic():
    z, h, a, b = sp.symbols('z h a b')
    i = sp.eye(2)
    # Generic q and both exceptional q. The two embeddings send h to h and -h.
    for q, root in [(z, z-1/z), (sp.S.One, h), (sp.S.NegativeOne, h)]:
        delta = root**2
        m = -q-1/q
        w = 1 if q == 1 else root if q == -1 else 1+q
        d = sp.cancel(q/w**2)
        c = sp.Matrix([[0, 1], [d, 0]])
        pure = sp.Matrix([[a, b], [b, d*a]])
        if q == 1:
            t0, t1 = (i+c)/2, (i-c)/2
            step, ratio, sq = t0+delta*t1, 1, 1
        elif q == -1:
            t0, t1 = i, c
            step, ratio, sq = c, -2*h, 1/delta
        else:
            t0, t1 = i+(2-m)*c/2, c/2
            step, ratio, sq = i+2*c, 1+1/q, 1/(m-2)
        t, tb = t0+root*t1, t0-root*t1
        equal(t, w*c*tb)
        equal(tb*tb, ratio*step)
        equal(t*pure, pure*t.T)
        equal(tb*pure, pure*tb.T)
        equal(step*pure, pure*step.T)
        assert sp.cancel(step.det()-delta*sq**2) == 0
        p = sp.diag(w, 1)
        right = tb.inv()*p
        cp = sp.Matrix([[0, 1], [q, 0]])
        equal(t*right, p*cp)
        equal(tb*right, p)
        n = p.inv()*pure*right.inv().T
        equal(n, n.T)
        equal(n*cp.T, cp*n)
        print('Symbolic normalization and translation', q, flush=True)


def translated(x):
    # Construct the window from three different successive edges.
    g = x.two_step()
    y = x.translate(1)
    assert sp.sqrt(y.norm/x.norm/x.delta).is_Rational
    for t in range(-2, 2):
        assert carries(x.translate(t).edge(), x.translate(t+2).edge(), g, g)
    assert (compare(x, y) is not None) == (fields(x) == (1,))
    edges = [[list(primitive(c)) for c in x.translate(i).edge().columnspace()]
             for i in range(3)]
    u, v = (intersections(edges[i], edges[i+1], 2) for i in (0, 1))
    assert len(u) == len(v) == 4
    w = intersections(u, v, 3)
    assert len(w) == 1
    assert recognize(sp.Matrix(16, 16, primitive(sp.Matrix(w[0]))), as_only=True) is True


def over_field(edge, y, pair, radicand):
    k = sp.QQ if radicand == 1 else sp.QQ.algebraic_field(sp.sqrt(radicand))
    l, r = pair
    assert _dm(l, k).det() and _dm(r, k).det()
    assert _dm(y, k).rank() == 6
    m = sp.Matrix.hstack(edge, sp.kronecker_product(l, r)*y)
    assert _dm(m, k).rank() == 6


def check():
    a = sp.Matrix(4, 4, lambda i, j: (i+1)**j)
    b = sp.Matrix(4, 4, lambda i, j: (i+2)**(3-j))
    frame = sp.kronecker_product(a, b)
    change = sp.Matrix(6, 6, lambda i, j: (i+1)**j)
    for x in [Nonsplit(-2, 2, 1, 3), Nonsplit(-2, -1, 2, 1),
              Nonsplit(2, -1, 1, -3), Nonsplit(2, -3, 1, 2),
              Nonsplit(3, 5, 1, 3), Nonsplit(0, -4, -3, 2),
              Nonsplit(-2, -3, -1, 4)]:
        translated(x)
        edge = frame*x.edge()*change
        key, delta = analyze(edge)
        assert key == ('mixed', x.m) and sp.sqrt(x.delta/delta).is_Rational
        z, maps = identify(edge)
        assert carries(z.edge(), edge, *maps)
        assert compare(x, z) is not None
        assert isomorphism(x.edge(), edge) is not None
        assert (ordinary(edge) is not None) == (fields(x) == (1,))
        lifts = shifts(edge)
        assert tuple(lifts) == fields(x)
        for k, (y, pair) in lifts.items():
            over_field(edge, y, pair, k)
        print('AS, inverse and shifts', x, fields(x), flush=True)
    for x in [MinusTwo(2, 1, 3), MinusTwo(1, -1, -7), PlusTwo(3, 1, 3),
              PlusTwo(5, 3, 3), Diagonal(2, 3, 5, 1, 3)]:
        edge = frame*x.edge()*change
        model, pair = identify(edge)
        assert carries(model.edge(), edge, *pair)
        if isinstance(x, MinusTwo):
            assert isinstance(model, Nonsplit) and model.delta == -1
            assert sp.sqrt(abs(model.norm/x.c)).is_Rational
        elif isinstance(x, PlusTwo):
            assert isinstance(model, Diagonal) and model.q == -1
            assert sp.sqrt(model.norm/x.value).is_Rational
        else:
            assert compare(x, model) is not None
        graded, pair = ordinary(edge)
        assert carries(graded.edge(), edge, *pair)
        print('Rational lift', x, flush=True)


if __name__ == '__main__':
    symbolic()
    check()
