#!/usr/bin/env python3
"""Exact cubic divisor and codimension-one identities on the free linear chart."""
import sympy as sp
import cubic_cone_genus_two_cusp_double_joint_free_two_six as source


def verify():
    data = source.model('linear')
    A, B, C, D, E, F = source.Y
    b, r, n, c = source.b, source.rho, source.nu, source.c
    m, p = b+1, b*b+b+1
    X, S, T = E-r*F, B+c*E, C+b*r*E+m*c*F
    L = m*D-b*X
    W = b*b*S/m - 2*b*b*r*T/m**2 + (
        b**3*r*r/m**2+b*m*c+b*b*(n-2*c)/m)*X
    G = S*F**2-D*X**2
    x, s, w = sp.symbols('x s w')
    transform = {E:x+r*F, B:s-c*(x+r*F), C:w-b*r*(x+r*F)-m*c*F}
    H = (b*A*F - T*T + p*S*D - b*m*S*X
         + 2*b*r*(T*D+b*S*F)/m - b*r*r*D*D - b*m*r*S*F
         - b*m*c*X*X - b*(n-2*c)*X*D - 2*b*c*r*D*F - b*(c*c-n*c)*F*F)
    assert sp.cancel(G.subs(dict(zip(source.Y, data['inputs'])), simultaneous=True)) == 0
    in_s2 = {F:0, D:b*x/m}
    H_new = H.subs(transform, simultaneous=True).expand()
    W_new = W.subs(transform, simultaneous=True).expand()
    assert sp.cancel((H_new+w*w+x*W_new).subs(in_s2)) == 0
    assert sp.cancel((X*L - T*F).subs(dict(zip(source.Y, data['inputs'])),
                                      simultaneous=True)) == 0
    boundary = H_new.subs({x:0, F:0})
    residue = s - w*w/(m*m*D)
    assert sp.cancel(p*m*m*D*residue - b*(w-m*r*D)**2 - m*m*boundary) == 0
    double = sp.cancel(boundary + (w-b*r*D/m)**2)
    numerator, denominator = sp.fraction(double)
    assert sp.rem(numerator, p, b) == 0
    assert source.common.unit_on_chart(denominator, data['unit_factors'])
    print('linear F-saturation and both boundary residues PASS')


if __name__ == '__main__':
    verify()
