"""Rational forms, cyclic descents and ordinary inverse maps."""
from itertools import product

import numpy as np
import sympy as sp
from sympy import Matrix, kronecker_product as kron

from finite_rank_recognition import recognize
from indexed_comparison import primitive
from split_forms import (cyclotomic_window, identify, jordan_form, jordan_square)
from split_graded import (G_ISO, I4, N, datum, jordan, nakayama, relations, top_line)
from split_inverse import Outside, recover
from split_representatives import (I, J, T, Z, _modulo, _swap_basis, boundary_blocks,
                                   isolated_data)
from verify_septic_inverse import frames


FRAME = Matrix([[2, 1, 0, -1], [0, 3, 1, 0], [0, 0, 1, 0], [1, 0, 2, 1]])
MOVE = kron(FRAME, FRAME)
MISMATCH, CHANGE = frames()


def verify_traces():
    f = boundary_blocks(1, 0)[0]
    v = sp.Symbol('v')
    for e in (-1, 1):
        g = jordan(e, v)
        a, b = g[:2, :2], g[2:, 2:]
        assert b.T == e*b
        assert sp.expand((kron(a.inv(), I)*f*kron(I, b)).trace()) == 2*v
    u = _swap_basis(T)
    g = (u*G_ISO*u.inv()).applyfunc(_modulo)
    assert g[:2, 2:] == g[2:, :2] == sp.zeros(2)
    f = isolated_data(T)[0][0]
    l = kron(g[:2, :2].inv(), I)*f*kron(I, g[2:, 2:])
    assert _modulo(l.trace()) == (T-1)/2
    print('ordinary traces, both Jordan signs and isolated orientation')


def check(edge, p, norm=None, n=None):
    key, delta, nu = identify(MOVE*edge*CHANGE)
    assert key == p
    if norm is not None:
        assert sp.sqrt(norm/delta).is_Rational
        assert sp.sqrt(norm/jordan_square(MISMATCH*edge*CHANGE)).is_Rational
    else:
        assert delta is None
    if n is not None:
        assert nu == FRAME*n*FRAME.inv()
    wrong = MISMATCH*edge*CHANGE
    assert recover(wrong)[0] in ('jordan', 'isolated', 'extra')
    try:
        identify(wrong)
    except Outside:
        return
    raise AssertionError('Arbitrary independent frames made an ordinary presentation')


def verify_jordan():
    for e, (a, b) in product((-1, 1), [(1, 1), (1, 2), (3, 2), (2, 3), (3, 4)]):
        v = sp.Rational(-e, 3)
        p = datum('jordan', e, v)
        norm = a*a+b*b
        r = jordan_form(e, v, a, b)
        if norm == 25:
            assert r == relations(p)
        else:
            h = sp.sqrt(norm)
            z = (a+h)/b
            c = sp.diag(J/z, Z)
            f = sp.diag(Matrix([[1, h], [-1/z, h/z]]), 1, h)
            co = f.xreplace({h: -h})
            assert (c*co-f).applyfunc(sp.cancel).is_zero_matrix
            assert (c*c.xreplace({h: -h})-I4).applyfunc(sp.cancel).is_zero_matrix
            flat = kron(f, f)*r
            dual = Matrix.hstack(*relations(p).T.nullspace()).T
            assert (dual*flat).applyfunc(sp.cancel).is_zero_matrix
        check(r, p, norm)
    for a, b in [(1, 0), (0, 1), (1, 1), (3, -1), (-7, 3)]:
        p = datum('isolated', a, b)
        check(relations(p), p, n=nakayama(p))
    print('ten Jordan forms and five isolated inputs, common and independent changes of frames')


def group_ring(e):
    """The complete Gauss matrix before reduction by the seventeenth cyclotomic."""
    return {pow(3, i, 17): N**((-e*i) % 8) for i in range(16)}


def transform(w, coeffs):
    """Multiply separately at each of the four slots in ZZ[C_17]."""
    x = np.zeros((17, 4, 4, 4, 4), dtype=object)
    x[0] = np.array([int(y) for y in w], dtype=object).reshape(4, 4, 4, 4)
    for axis in range(1, 5):
        acc = np.zeros_like(x)
        for exponent, f in coeffs.items():
            m = np.array([int(y) for y in f], dtype=object).reshape(4, 4)
            mul = np.tensordot(m, x, axes=([1], [axis]))
            acc += np.roll(np.moveaxis(mul, 0, axis), exponent, axis=0)
        x = acc
    assert (x[1:] == x[1]).all()
    return Matrix(16, 16, primitive(Matrix(list((x[0]-x[1]).flat))))


def verify_cyclotomic():
    for e in (1, 2, 3):
        plus, minus = group_ring(e), group_ring(-e)
        assert len(plus) == len(minus) == 16
        assert all(m == N**e*plus[(3*i) % 17] for i, m in plus.items())
        p = [sp.zeros(4) for _ in range(17)]
        for i, j in product(plus, minus):
            p[(i+j) % 17] += plus[i]*minus[j]
        assert p[0] == 16*I4 and p[1:] == [-I4]*16
        for j in (0, 2):
            z = cyclotomic_window(j, e)
            assert z == transform(cyclotomic_window(j, 0), plus)
            assert recognize(z, as_only=True) is True
            r = z.T.rref()[0][:6, :].T
            assert top_line(r) == tuple(z)
            check(r, ('eighth', j), n=N)
    print('six descents via two independent expansions in seventeenth roots, AS and recovery')


def verify():
    verify_traces()
    verify_jordan()
    verify_cyclotomic()


if __name__ == '__main__':
    verify()
