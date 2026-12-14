"""Two exact QQ checks of the tangent intersection in the four-slot space."""
from itertools import product

from flint import fmpq_mat
import sympy as sp

from finite_rank_recognition import recognize


def hankel(values):
    return sp.Matrix(6, len(values)-5, lambda i, j: values[i+j])


def rank(columns):
    rows = [[str(c) for c in mat] for mat in columns]
    return fmpq_mat(rows).rank()


def chart(g, h):
    assert g == hankel(list(g[0, :])+list(g[1:, -1]))
    assert h == hankel(list(h[0, :])+list(h[1:, -1]))
    inv = g.inv()
    extra = inv*h
    m = sp.Matrix.hstack(*(sp.eye(6)[:, i:i+4] for i in range(3)), extra)
    jets = []
    for col in range(20):
        dg = hankel([int(i == col) for i in range(11)])
        dh = hankel([int(i+11 == col) for i in range(9)])
        dm = sp.zeros(6, 12).row_join(inv*(dh-dg*extra))
        left = dm.T*g*m
        jets.append(left+left.T+m.T*dg*m)
    return m.T*g*m, jets


def orbit(w):
    for i, j in product(range(4), repeat=2):
        e = sp.zeros(4)
        e[i, j] = 1
        for a in (sp.kronecker_product(e, sp.eye(4)), sp.kronecker_product(sp.eye(4), e)):
            yield a*w
            yield w*a.T


def check(root):
    # d=x, l=x-root, c3=x^3+2.  root=0 tests a double root of ell.
    t = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
    y = [2, 3]
    for j in range(7):
        y.append(root*y[-1]+t[j+4]+2*t[j+1])
    g, h = hankel(t), hankel(y)
    w, left = chart(g, h)
    assert recognize(w, as_only=True) is False
    x = sp.Symbol('x')

    def mult(poly, width):
        return sp.Matrix(width+sp.degree(poly, x), width,
                         lambda i, j: sp.expand(poly*x**j).coeff(x, i))

    linear, cubic = x-root, x**3+2
    L = g.inv()*h
    a = mult(linear, 5).row_join(mult(cubic, 3))
    b = mult(x, 5).row_join(L*mult(x, 3))
    piv = a.rref()[1]
    transport = b[:, piv]*a[:, piv].inv()
    assert transport*a == b and transport.det()
    J = mult(linear, 3).row_join(mult(cubic, 1))
    K = mult(x, 3).row_join(sp.eye(4)[:, 0])
    g2 = transport.T*g*transport
    h2 = transport.T*g*sp.eye(6)[:, :3].row_join(L[:, 0])*J.inv()
    w2, jets = chart(g2, h2)
    swap = [4*j+i for i, j in product(range(4), repeat=2)]
    frame = sp.kronecker_product(K.inv(), J)[:, swap]
    assert frame.T*w2*frame == w
    right = [frame.T*v*frame for v in jets]
    base = list(orbit(w))
    ranks = [rank(base+s) for s in ([], left, right, left+right)]
    assert ranks == [61, 73, 73, 74], ranks
    print(f'PASS QQ root={root}: orbit, both charts, sum = {ranks}')


if __name__ == '__main__':
    check(1)
    check(0)
