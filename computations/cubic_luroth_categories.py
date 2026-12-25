"""A marked Cayley point on the pentalateral locus and the rank-ten derivative."""
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_luroth import inverse, determinant, smooth, Q, net
from cubic_polar_net import alternating, injection, B

s, t = B
MARK = sp.Matrix([0, 1, -1, 0])


def normal(r):
    return tuple(u+v for u, v in zip(tuple(r)+(0,), (0, 1, -2, 1, 0, 0))), (0,)+tuple(r)


def form(w):
    d = len(w)-1
    return sum(c*s**(d-i)*t**i for i, c in enumerate(w))


def example():
    a, b = normal((1, 2, 3, 4, 5))
    f = inverse(a, b)
    return (smooth(determinant(f), Q), tuple(MARK.dot(m*MARK) for m in net(f)),
            alternating(net(f)).rank())


def derivative():
    r = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f'r{min(i,j)}{max(i,j)}'))
    da = alternating((r, sp.zeros(4), sp.zeros(4)))
    x, y = (injection(*v).T.reshape(12, 1) for v in ((1, 0), (0, 1)))
    return x.dot(da*y)


if __name__ == '__main__':
    a, b = normal(sp.symbols('r:5'))
    print('fixed divisor:', sp.factor(t*form(a)-s*form(b)))
    print('smooth mod 101, mark, rank:', example())
    print('variation:', derivative())
