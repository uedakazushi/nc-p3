"""Verify the normalization and affine surface identities of the free square chart."""
import sympy as sp
import cubic_cone_genus_two_cusp_double_joint_free_two_six as source


def verify():
    b, rho, nu = source.b, source.rho, source.nu
    m = 1 + b
    A, B, C, D, E, F = source.Y
    Q = m*B*F - C*(E+rho*F) - b*D*(D+rho*E)
    R = D*F-E**2
    B0 = (m*B-rho*C)/b
    C0 = C/b+rho*D
    assert sp.expand(Q/b-(B0*F-C0*E-D**2)) == 0
    data = source.model('square', verify=False)
    coord = dict(zip(source.Y, data['inputs']))
    for eq in (Q, R):
        assert sp.expand(eq.subs(coord, simultaneous=True)) == 0
    s, t, x, y = sp.symbols('s t x y')
    T = t**3*y
    scroll = {B:t*x, C:s*x-T, D:s*t**2*y, E:s**2*t*y, F:s**3*y}
    for eq in [B*F-C*E-D**2, R, T**2+C*T-B*D,
               T*D-B*E+C*D, T*E-D**2, T*F-D*E]:
        assert sp.expand(eq.xreplace(scroll)) == 0
    z, w = sp.symbols('z w')
    H = C+b*z**3
    P = m**2*(z-rho)*A-H**2-m*(nu-m*z**2)*(z-rho)*H-b*m**2*z**4*(z-rho)**2
    t0, u0, v0 = data['source_variables']
    inputs = [sp.cancel(f.subs({t0:1/z, u0:w, v0:1})*z**5) for f in data['inputs']]
    affine = dict(zip(source.Y, inputs))
    assert sp.expand(P.subs(affine, simultaneous=True)) == 0
    assert sp.expand(H.subs(affine, simultaneous=True)-m*z**2*(z-rho)*w) == 0
    Q3 = (b*A*(E-rho*F)-b*m*B*D+2*b*m*rho*B*E-b*(2*m*rho**2+nu)*B*F-C**2
          -2*b*rho*C*D+2*rho*(m*nu+b*rho**2)*C*F-b**2*rho**2*D**2
          +2*b*rho*(m*nu+b*rho**2)*D*E)
    # F=1 reconstructs D and B from Q,R, without using the surface equation.
    chart = {D:z**2, E:z, F:1, B:(C*(z+rho)+b*z**2*(z**2+rho*z))/m}
    difference = sp.cancel(m**2*Q3.subs(chart, simultaneous=True)-b*P)
    assert sp.rem(difference,b**2+b+1,b) == 0
    assert Q3.subs({D:0,E:0,F:0}) == -C**2
    print("free square H6 scroll normalization, conductor identities, exceptional complete intersection PASS")


if __name__ == '__main__':
    verify()
