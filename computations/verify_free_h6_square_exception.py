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
    # The two scroll planes govern descent of the defining quadric.
    W = sp.symbols("W")
    G = m**2*A*(E-rho*F)-(C+b*W)**2-m*(C+b*W)*(nu*(E-rho*F)-m*(W-rho*D))-b*m**2*(W-rho*D)**2
    true_coords = {W:T, C:b*(s*x-T-rho*s*t**2*y), D:s*t**2*y, E:s**2*t*y, F:s**3*y}
    scroll_G = G.xreplace(true_coords)
    assert sp.expand(scroll_G.subs(y,0)+b**2*(s*x)**2) == 0
    assert sp.expand(scroll_G.subs(s,0)+b*m**2*(t**3*y)**2) == 0
    assert sp.expand(G.xreplace({E:z,F:1,D:z**2,W:z**3})-P) == 0
    lam = m**2/b
    L = lam*(s*x-T)+(lam-1)*T
    assert sp.expand(L.subs(y,0)-lam*s*x) == 0
    assert sp.expand(L.subs(s,0)+t**3*y) == 0
    u = sp.symbols('u')
    assert sp.cancel((1+u)**2/(1-u)**4+(u-1)/(1-u)**3-4*u/(1-u)**4) == 0
    p = b**2+b+1
    old = sp.Matrix(data['old_kernel'])
    col = sp.Matrix([
        [C+m**2*rho*D+(m*nu-p*rho**2)*E-m*nu*rho*F,
         -B-(m*rho**2+nu)*D+m*rho**3*E+nu*rho**2*F,-D+rho**2*F],
        [b*m*(D-rho*E), C+b*rho**2*E, 0],
        [-p*B, A+m*rho*B, 0],
        [-m*A, rho*A, B],
    ])
    assert (old.T*col.subs(coord, simultaneous=True)).applyfunc(sp.expand).is_zero_matrix
    boundary = col.subs({C:0,D:0,E:0,F:0})
    assert sp.factor(boundary[[0,2,3],:].det()+p*B**3) == 0
    print("Both square charts: normalization, conductor, residual cubics, exceptional complete intersection and kernel minor PASS")


if __name__ == '__main__':
    verify()
