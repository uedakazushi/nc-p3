"""The signed permutation action and the two-unit blowup."""
from itertools import permutations

from sympy import Matrix, cancel, diag, eye, symbols

EXPONENTS = Matrix([[1, 1, 3], [1, -3, -1], [-3, 1, -1], [1, 1, -1]])
P_V_W = Matrix([[1, -1, 0, 0], [0, 0, 1, 1], [0, 0, 1, -1]])
h, m, e, a = symbols("h m e a", nonzero=True)


def action(perm):
    """Basis p = u1-u2, v = u3+u4, w = u3-u4 on log face coordinates."""
    p = eye(4)[list(perm), :]
    u = Matrix.vstack(P_V_W, Matrix([[1]*4]))
    return (p.det()*u*p*u.inv())[:3, :3]


def orientations():
    return {action(p).det() for p in permutations(range(4))}


def blowup():
    w, alpha, beta = 1-h*e, a, a*(1-m*e)

    def limit(f):
        return cancel(f/e).subs(e, 0).expand()
    r = limit(alpha/(w**3*beta)-1)
    s = limit(w*alpha/beta-1)
    third = limit(w/alpha-1/(w*beta))
    return (r, s), (limit(1-w), limit(alpha-beta), third)


if __name__ == "__main__":
    print("Log-volume determinants", orientations())
    print("Face chart determinant", EXPONENTS[[0, 2, 3], :].det())
    print("Transpositions", action((1, 0, 2, 3)), action((0, 1, 3, 2)))
    print("Exceptional direction and three corrections", blowup())
