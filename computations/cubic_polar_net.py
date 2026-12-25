"""Polar planes and the binary octic recovered from a net of quadrics."""
from functools import cache
import sympy as sp

F = (2, 1, 4, -1, 5, 0, -2, 3, -3)
Q = sp.symbols('x y z')
W = sp.symbols('w:4')
B = sp.symbols('s t')


def net(f=F):
    return tuple(sp.Matrix(4, 4, lambda i, j: f[i+j+k]) for k in range(3))


def alternating(mats):
    a, b, c = mats
    z = sp.zeros(4)
    return sp.BlockMatrix([[z, -c, b], [c, z, -a], [-b, a, z]]).as_explicit()


def injection(s, t):
    return sp.Matrix([[s, 0, 0], [t, s, 0], [0, t, s], [0, 0, t]])


def twisted():
    b = injection(*B)
    return [
        sp.expand((-1)**(i+1)*b.extract([j for j in range(4) if j != i], range(3)).det())
        for i in range(4)]


def polar(f, variables):
    n = len(variables)
    return sp.expand(sum(f[i+j+k]*variables[i]*variables[j]*variables[k]
                         for i in range(n) for j in range(n) for k in range(n)))


def derivative_check():
    f = sp.symbols('f:9')
    a = f+(sp.Symbol('c'),)
    cube = polar(a, W)
    return [sp.expand(cube.diff(W[i])-3*sp.Matrix(W).dot(m*sp.Matrix(W)))
            for i, m in enumerate(net(f))]


def smooth(form, variables, p=101):
    equations = [form.diff(x) for x in variables]
    for i, u in enumerate(variables):
        chart = [h.subs(u, 1) for h in equations]
        v = variables[:i]+variables[i+1:]
        if not sp.groebner(chart, *v, modulus=p).contains(sp.Integer(1)):
            return False
    return True


@cache
def example():
    m = net()
    d = sp.expand(sum((q*h for q, h in zip(Q, m)), sp.zeros(4)).det())
    return (alternating(m).rank(), smooth(d, Q), smooth(polar(F, Q), Q),
            smooth(sum(sp.binomial(8, i)*F[i]*B[0]**(8-i)*B[1]**i for i in range(9)), B))


if __name__ == '__main__':
    print('maximal minors:', twisted())
    print('polar derivatives:', derivative_check())
    print('rank, smooth quartic, cubic and binary octic modulo 101:', example())
