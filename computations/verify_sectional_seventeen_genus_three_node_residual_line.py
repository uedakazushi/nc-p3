"""Verify the rank-one subtraction on the repeated-root plane and its residual line."""

import sympy as sp


def verify():
    y, t, ell, a, b, c, d, e, f = sp.symbols('y t ell a b c d e f')
    block = sp.Matrix([[a,b,c],[b,d,e],[c,e,f]])
    direction = sp.Matrix([1,0,0])
    reduced = y*block + ell*direction*direction.T
    residual = y*block.det() + ell*(direction.T*block.adjugate()*direction)[0]
    assert sp.expand(reduced.det() - y*y*residual) == 0
    # The square pivot gives y^2 in addition to t^3 and the reduced determinant.
    m = sp.Matrix([y, 1, 2, 3])
    sample = sp.diag(0, t*reduced.subs({a:1,b:2,c:0,d:0,e:1,f:1})) + m*m.T
    assert sp.expand(sample.det() - y**4*t**3*residual.subs({a:1,b:2,c:0,d:0,e:1,f:1})) == 0
    print('PASS: rank-one subtraction, L^4 R^3 and residual linear factor')


if __name__ == '__main__':
    verify()
