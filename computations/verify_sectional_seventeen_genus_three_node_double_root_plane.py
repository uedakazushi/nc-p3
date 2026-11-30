"""Check the polynomial plane identity for the double-root nodal Schur block."""

import sympy as sp


def check():
    s,t,y,h = sp.symbols('s t y h')
    ell = s-t
    core = sp.Matrix([[s*s+t*t, ell*(s+t)], [ell*(s+t), ell**2]])
    w = sp.Matrix([0, 1])
    jet = sp.Matrix([s+t, ell])
    assert core*w == ell*jet
    assert sp.factor(core.det()) == -2*s*t*(s-t)**2
    gcd = sp.cancel(core.det()/ell)
    assert all(sp.cancel(a-b) == 0 for a, b in zip(core.adjugate()*jet, gcd*w))
    # At t=0 the rank-one square column is (s+y, s+h*y, y, 0).
    col = sp.Matrix([s+y, s+h*y, y, 0])
    column_p = sp.Matrix([y*(s+t)+y*y, y*(ell+h*y), y*y, 0])
    column_w = sp.Matrix([core[0,1]+y*((1+h)*s-t)+h*y*y,
                          core[1,1]+y*(2*h*s+t)+h*h*y*y,
                          y*(ell+h*y), t*y])
    assert (column_w-col*(s+h*y)).subs(t,0).applyfunc(sp.expand) == sp.zeros(4,1)
    combined = ((ell+h*y)*column_p-y*column_w)/(y*y*t)
    assert combined.applyfunc(sp.cancel) == sp.Matrix([h, -2*h-1, 0, -1])
    print('PASS: double-root cubic interpolation and the constant plane column')


if __name__ == '__main__':
    check()
