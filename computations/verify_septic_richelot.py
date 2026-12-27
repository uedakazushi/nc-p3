"""Exact normalizations in the three-pair Richelot description of the logarithmic locus."""
from sympy import Matrix, diff, expand, eye, resultant, symbols

B = Matrix([[0, 0, 1], [0, -2, 0], [1, 0, 0]])


def dual_forms():
    """Use denominator-free coefficient matrices for the Wronskian."""
    x, z = symbols("x z")
    p = Matrix(3, 3, symbols("a:9"))
    d = p.det()
    g = p.adjugate().T * B
    v = Matrix([1, x, x**2])
    q = p*v
    w = diff(q[0], x)*q[1] - diff(q[1], x)*q[0]
    return tuple(expand(e) for e in (
        (q.T*g*v.subs(x, z))[0] - d*(x-z)**2,
        w + (g*v)[2], g.det() - 2*d**2))


def involution():
    a, b, c = symbols("a b c")
    h = Matrix([[a, b], [c, -a]])
    s = Matrix([[a**2, -2*a*c, c**2], [-a*b, b*c-a**2, a*c],
                [b**2, 2*a*b, a**2]])
    t = Matrix([[-a, c], [b, a]])
    return tuple(expand(e) for e in (
        s.det()-h.det()**3, *(t*t+h.det()*eye(2)),
        *(s*B.inv()*s.T-h.det()**2*B.inv())))


def roots():
    x = symbols("x")
    p = Matrix(2, 3, symbols("a:6"))
    q = p*Matrix([1, x, x**2])
    gram = p*B.inv()*p.T
    return expand(gram.det() + resultant(*q, x))


def reflection():
    p = Matrix(symbols("p:3"))
    r = eye(3) - 2*p*p.T
    norm = (p.T*p)[0]
    return tuple(expand(e) for e in (
        r.trace()-1+2*(norm-1),
        *(r.minor_submatrix(i, i).det()+r[i, i]+2*(norm-1)
          for i in range(3)),
        *(r*r-eye(3)-4*(norm-1)*p*p.T)))
