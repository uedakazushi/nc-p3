"""Verify the two elliptic models and the involutions in the triple crossing."""
from sympy import Matrix, cancel, diag, symbols


def matched_pairs():
    e, l = symbols('e l', nonzero=True)
    r = -2*(e+1)**2/(e-1)**2
    forms = Matrix([[e, l, 1], [e, -l, 1], [-1/e, 0, 1]])
    gram = Matrix([[0, 0, 1], [0, -1, 0], [1, 0, 0]])
    gram[1, 1] /= 2
    twisted = (forms*gram[::-1, :]*forms.T).subs(l**2, -2*(1+e**2))
    usual = (forms*gram*forms.T).subs(l**2, -2*(1+e**2))
    d = diag(r/(r-2), r/(r-2), -(r+2)/(r-2))
    norm = diag(2+2*e**2, 2+2*e**2, 1+1/e**2)
    return tuple(cancel(v) for v in (*(twisted-norm), *(d*norm-usual).diagonal()))


def elliptic_models():
    e, z = symbols('e z', nonzero=True)
    p = (z-1/e)*(z**2+2*(e**2+e+1)*z+e**2)
    a = 2*(e+1)*(e**2+1)/e
    b = (e+1)**2*(e**2+1)/e**2
    x, t = z-1/e, 1/z-e
    X = -2*e*t
    return tuple(cancel(v) for v in (
        p-x*(x*x+a*x+b), z*p/(-e*z**4)-t*(t*t+a*t/e+b),
        X*(X*X-2*a*X+a*a-4*b)-(-2*e)**3*t*(t*t+a*t/e+b),
        a**2/b - 4*(e**2+1)))


def gluing():
    e, r, z = symbols('e r z', nonzero=True)
    k = 4*(r-2)/(r+2)
    s = -2*(e+1)**2/(e-1)**2
    w = e**2/z
    delta = -2*e*(1/z-1/w)
    return tuple(cancel(v) for v in (
        delta-2*(z-w)/e, k.subs(r, s)-2*e-2/e, k.subs(r, 4/r)+k,
        k.subs(r, 0)+4,
        cancel(k.subs(r, 1/r)).subs(r, 0)-4))
