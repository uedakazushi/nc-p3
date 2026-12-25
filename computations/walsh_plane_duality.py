"""The dihedral cover and an integral example for the anti-invariant lattices."""

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form


def switch():
    w, u = sp.symbols("w u")
    W, U = (w+u)/sp.sqrt(2), (w-u)/sp.sqrt(2)
    F, Q = w**2*u**2, -(w**2+u**2)/2
    return [sp.expand(t) for t in [
        W**2+U**2+2*Q, W**2*U**2+F-Q**2, W**4+2*Q*W**2+Q**2-F,
        (W+U)/sp.sqrt(2)-w, (W-U)/sp.sqrt(2)-u]]


def group():
    r, s = sp.diag(-1, 1), sp.diag(1, -1)
    t = sp.Matrix([[0, 1], [1, 0]])
    return r, s, t


def model():
    # A lattice example <2>^2 + D4(-1)^3, in simple root coordinates.
    # The geometric calculation in the text does not require a choice of basis.
    D = sp.Matrix([[1, -1, 0, 0], [0, 1, -1, 0],
                   [0, 0, 1, -1], [0, 0, 1, 1]]).T
    C = sp.diag(sp.eye(2), D, D, D)
    G = C.T*sp.diag(2, 2, -sp.eye(12))*C
    J = sp.diag(*([sp.Matrix([[0, -1], [1, 0]])]*7))
    return G, C.inv()*J*C


def factors(M):
    assert all(x.is_Integer for x in M)
    return [abs(a) for a in smith_normal_form(M, domain=sp.ZZ).diagonal() if abs(a) > 1]


def verify():
    G, J = model()
    A = sp.eye(G.rows)+J
    assert A.T*G*A == 2*G
    assert all(x.is_Integer for x in G*A/2)
    # A times the dual is contained in the extension by (1,1,0,...,0)/2.
    D = A*G.inv()
    assert all(x.is_Integer for x in D[2:, :])
    assert all(x.is_Integer for x in D[0, :]-D[1, :])
    assert all(x.is_Integer for x in 2*D)
    return G.det(), A.det(), abs(D.det())


if __name__ == "__main__":
    print("exchange:", switch())
    print("determinants:", verify())
    print("quotient:", factors(sp.eye(14)+model()[1]))
