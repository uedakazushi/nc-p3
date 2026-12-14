"""Exact normal form and quadrics on the four-trisecant locus over Q.

Use bases (e,w), (r,p) and the independent covectors psi,theta and
phi,rho.  The only divisions are by coefficients proved units in the text.
"""
from sympy import Matrix, eye, symbols, cancel, groebner


def zero(M):
    assert all(cancel(t) == 0 for t in M), M


def check():
    xi, zeta, nu, ups, j, ell = symbols("xi zeta nu ups j ell", nonzero=True)
    eps, sig = -xi*zeta*nu, -xi*zeta*ups
    a, b, c, d = symbols("a b c d")
    psi, theta = Matrix([[a, sig]]), Matrix([[eps, b]])
    phi, rho = Matrix([[c, nu]]), Matrix([[ups, d]])
    r, p = eye(2)[:, 0], eye(2)[:, 1]
    U, V = Matrix(2, 2, symbols("U:4")), Matrix(2, 2, symbols("V:4"))
    n, h, alpha = xi/zeta, nu/ups, j/ell
    k, m = n/ell, n/j
    # Lower-case j,ell,k,m here are the scaled J,L,K,M coefficients.
    s = ((alpha*rho*U*p - n*phi*U*r)/nu)[0]
    t = ((alpha*rho*V*p - n*phi*V*r)/ups)[0]
    Pp, Qr = n*U*r+s*p, alpha*V*p
    rhoPr = alpha/h*rho*U*p - j/h*phi*V*p + j*rho*V*r
    Pr = phi.col_join(rho).inv() * (alpha*rho*U*r).col_join(rhoPr)
    Qp = k*U*p - h*(m*Pr - n*V*r) + t*p
    P, Q = Pr.row_join(Pp).applyfunc(cancel), Qr.row_join(Qp).applyfunc(cancel)
    zero(phi*P-alpha*rho*U)
    zero(Q*r-alpha*V*p)
    zero(rho*P-s*rho+(ell*phi*Q-n*phi*U)/h-j*rho*V)
    zero(rho*Q-t*rho-n*phi*V)
    D = zeta*p*rho
    zero(eps*(P*D-D*P) - p*(sig*(zeta*ell*phi*Q-xi*phi*U)-eps*zeta*j*rho*V)
         - eps*xi*U*r*rho)
    zero(sig*(Q*D-D*Q) - (sig*zeta*k*U*p-eps*(zeta*m*P*r-xi*V*r))*rho
         + sig*xi*p*phi*V)
    print("PASS: arbitrary T, both commutators and the two compatibility conditions")

    # Read the four equations against y = psi,theta. Rows indexed by x
    # can be left as columns, without any further division.
    A, B, G, H = symbols("A B G H")
    N = r*phi - c*eye(2)
    v = A*r/eps+B*p/sig
    P += xi*(psi*v)[0]*N
    Q += xi*(theta*v)[0]*N
    lam = ((A*a+B*eps)*phi-xi*phi*U+zeta*ell*phi*Q)/eps
    mu = ((A*sig+B*b)*r-xi*V*r+zeta*m*P*r)/sig
    for t,T in [(r,U),(p,V)]:
        X1 = ((A*psi+B*theta)*t)[0]*r-xi*T*r
        X2 = (theta*t)[0]*mu-zeta*k*T*p
        for z in (r,p):
            Z1 = (lam*z)[0]*(psi*t)[0]-zeta*j*(rho*T*z)[0]
            Z2 = ((A*psi+B*theta)*t)[0]*(phi*z)[0]-xi*(phi*T*z)[0]
            C = xi*r*phi
            zero((C*T-T*C)*z+r*Z2-X1*(phi*z)[0])
            for y,Y in [(psi,P),(theta,Q)]:
                yw, ye = (y*p)[0], (y*r)[0]
                Xe = (A*a+B*eps)*r-xi*U*r if y == psi else eps*mu-zeta*k*U*p
                Xw = (A*sig+B*b)*r-xi*V*r if y == psi else b*mu-zeta*k*V*p
                Ze = ((lam*z)[0]*a-zeta*j*(rho*U*z)[0] if y == psi
                      else (A*a+B*eps)*(phi*z)[0]-xi*(phi*U*z)[0])
                Zw = ((lam*z)[0]*sig-zeta*j*(rho*V*z)[0] if y == psi
                      else (A*sig+B*b)*(phi*z)[0]-xi*(phi*V*z)[0])
                assert cancel(ye*(Z1+zeta*j*(rho*T*z)[0])
                              -(psi*t)[0]*(Ze+zeta*ell*(phi*Y*z)[0])) == 0
                zero((theta*t)[0]*(Xw+zeta*m*Y*r)-yw*(X2+zeta*k*T*p))
                zero((Y*D-D*Y)*z+Xe*(rho*z)[0]-p*Zw)
    print("PASS: 32 scalar equations with the ten free coordinates")

    I = eye(2)
    E, W = r*psi, p*theta
    N, Np = r*phi-c*I, p*rho-d*I
    zero(N*Np-Np*N-nu*r*rho+ups*p*phi)
    X, Z = A*I+B*W/sig, B*I+A*E/eps
    Xp, Zp = G*I+H*W/eps, H*I+G*E/sig
    y, trow = A*r/eps+B*p/sig, G*psi/sig+H*theta/eps
    zero(X*Z-Z*X-A*B*(W*E-E*W)/(sig*eps))
    zero(Xp*Zp-Zp*Xp-G*H*(W*E-E*W)/(sig*eps))
    cross = [X*Zp-Zp*X+xi*zeta*nu*y*trow, Xp*Z-Z*Xp-xi*zeta*ups*y*trow]
    def coords(M):
        # mat columns in e,w; rows in psi,theta
        return (M*psi.col_join(theta).inv()).applyfunc(cancel)
    mixed = A*H/eps+B*G/sig
    zero(coords(cross[0])-Matrix([[-A*G/sig,-mixed],[0,-B*H/sig]]))
    zero(coords(cross[1])-Matrix([[A*G/eps,0],[mixed,B*H/eps]]))
    # Replace G,H by sig*g,eps*f.  Multipliers are units.
    g, f = symbols("g f")
    R = groebner([A*B, g*f, A*g, B*f, A*f+B*g], A, B, g, f, domain="QQ")
    assert R.reduce(A*f)[1] != 0
    for x in (A,B,g,f):
        assert R.reduce(A*f*x)[1] == 0
    print("PASS: five quadrics, four axes and the degree-two socle")


if __name__ == "__main__":
    check()
