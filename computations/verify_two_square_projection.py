"""Two chosen directions, directly in the 3 by 3 marked commutators.

Only Laurent monomials in xi, zeta, nu, omega are inverted.  The last
coefficient extraction clears det(phi;rho), a unit by the basis assumption.
No diagonalizability or random specialization.
"""
from itertools import product
from sympy import Matrix, eye, zeros, symbols, cancel


def comm(x, y):
    return x*y-y*x


def check():
    xi, zeta, nu, omega = symbols('xi zeta nu omega')
    a, b, c, d = symbols('a b c d')
    sigma, eps = -xi*zeta*omega, -xi*zeta*nu
    e, w = r, p = eye(2)[:, 0], eye(2)[:, 1]
    psi, theta = Matrix([[a, sigma]]), Matrix([[eps, b]])
    phi, rho = Matrix([[c, nu]]), Matrix([[omega, d]])
    A, B, C, D = e*psi, w*theta, xi*r*phi, zeta*p*rho
    g, h, f, i = r*theta, w*p.T, phi.T*psi, e*rho
    # For j,k,l,m only the specified one-sided factors are needed.
    cols = Matrix(2, 4, symbols('u:8'))
    j, k, l, m = cols[:, 0]*rho, p*cols[:, 1].T, cols[:, 2]*phi, r*cols[:, 3].T
    s, t = symbols('s t')
    v, u = e/eps+w/sigma, psi/sigma+theta/eps
    I = eye(2)
    triples = [[Matrix.diag(0, M)] for M in (A, C, B, D)]
    for x in (e, w):
        # Use x successively as each of the four normal arguments.
        X = s*(x.T*r)[0]*(I+B/sigma) + t*(x.T*p)[0]*(I+B/eps)
        Y = s*xi*(x.T*v)[0]*(r*phi-c*I)
        Z = s*(phi*x)[0]*(I+A/eps) + t*(rho*x)[0]*(I+A/sigma)
        T = t*zeta*(u*x)[0]*(p*rho-d*I)
        for block, mid, top, left in zip(triples, (X, Y, Z, T), (g, j, f, l), (h, k, i, m)):
            block.append(zeros(1, 1).row_join(x.T*top).col_join((left*x).row_join(mid)))
    G, Q, F, P = triples
    def entry(x, y, z, t0):
        return comm(G[x], F[z])[y, t0]+comm(Q[y], P[t0])[x, z]

    count = 0
    for indices in product(range(3), repeat=4):
        if indices.count(0) == 1:
            assert cancel(entry(*indices)) == 0
            count += 1
    assert count == 32
    J = comm(B, A)/(sigma*eps)
    rows = phi.col_join(rho)
    for y, t0 in product(range(1, 3), repeat=2):
        M = Matrix(2, 2, lambda x, z: entry(x+1, y, z+1, t0))
        leading = M.diff(s, 2)*s**2/2 + M.diff(s, t)*s*t + M.diff(t, 2)*t**2/2
        coeff = leading*rows.adjugate()
        for ind, variable in enumerate((s, t)):
            diff = coeff[ind, ind]-rows.det()*variable**2*J[y-1, t0-1]
            assert cancel(diff) == 0
    assert cancel((J*psi.col_join(theta).adjugate())[1, 0]*sigma
                  - psi.col_join(theta).det()) == 0
    print("PASS: 32 linear entries, both square coefficients, invertible normalization")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('assertions must be enabled')
    check()
