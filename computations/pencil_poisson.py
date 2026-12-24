"""The form on Gr(2,5) in a family crossing the elliptic Chow divisor."""

from functools import cache

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from interpolation_pencil import marks
from pointed_kernel import coefficients

u = sp.symbols('u')


def matrices(n, parameter):
    """Use 1,x^2-1 as pivots and x,y,xy as the last three columns."""
    d = (n+1)//2
    p = marks(d)[:n]
    c = coefficients(d)[:n, :n]
    U = sp.Matrix([[1+parameter*x*y, x*x-1] for x, y in p])
    V = sp.Matrix([[x, y, x*y] for x, y in p])
    s, t = U[:, 0], U[:, 1]
    # Quotient by simultaneous projective changes. Clear the row denominators.
    vert = sp.Matrix([[a*a, a*b, b*b] for a, b in U.tolist()])
    J = (-sp.diag(*t)*V).row_join(sp.diag(*s)*V).row_join(vert)
    P = sp.Matrix(n, n, lambda i, j: c[i, j]*(s[i]*t[j]-s[j]*t[i])**2)
    return J, P


def extract(n, parameter):
    J, P = matrices(n, parameter)
    rows = list(J.T.rref()[1])
    if len(rows) != 9:
        raise ValueError('Evaluation is not immersive')
    W = J[rows, :].inv()[:6, :]
    B = W*P[rows, rows]*W.T
    # Verify the pushed tensor using the entire quotient.
    K = sp.Matrix.hstack(*J[:, 6:].T.nullspace())
    R = K.T*J[:, :6]
    assert R*B*R.T == K.T*P*K
    return B


def pfaffian(B):
    if not B.rows:
        return sp.Integer(1)
    return sum((-1)**(j+1)*B[0, j]*pfaffian(B.extract(k, k))
               for j in range(1, B.rows)
               for k in [[i for i in range(1, B.rows) if i != j]])


@cache
def affine_form():
    """Invert one full minor over the rational function field."""
    J, P = matrices(11, u)
    rows = list(J.subs(u, 0).T.rref()[1])
    assert len(rows) == 9
    M = DomainMatrix.from_Matrix(J[rows, :].applyfunc(sp.expand))
    N = DomainMatrix.from_Matrix(P[rows, rows].applyfunc(sp.expand))
    M, N = M.unify(N, fmt='dense')
    inv, den = M.inv_den()
    W = inv[:6, :]
    raw = (W*N*W.transpose()).to_Matrix()
    den = M.domain.to_sympy(den)
    B = raw.applyfunc(lambda t: sp.cancel(t/den**2))
    assert B == -B.T
    return B


def chow():
    # At the four finite zeros of x^2-1, y^2 equals -24x.
    return sp.expand(u*(1-24*u*u)*(1+24*u*u))


def main():
    B = affine_form()
    print('Pfaffian', sp.factor(pfaffian(B)))
    print('normal bracket', B[2, 5])
    print('ranks', [B.subs(u, a).rank() for a in (0, 1)])
    print('coincidence using twelve evaluations', B.subs(u, 1) == extract(12, 1))


if __name__ == '__main__':
    main()
