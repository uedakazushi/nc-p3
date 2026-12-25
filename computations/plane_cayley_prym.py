"""A smooth contact-quartic example and the two rulings of its projected quadrics."""
import sympy as sp

X = sp.symbols('x y z')
T = sp.Symbol('t')
U = sp.Matrix(X)
A = sp.eye(3)
B = sp.diag(0, 1, 3)
C = sp.diag(2, 7, 11)


def model(a=A, b=B, c=C):
    i, j, k = [(U.T*m*U)[0] for m in (a, b, c)]
    q = a+2*T*b+T**2*c
    return (i*k-j*j).expand(), q.det().expand()


def smooth(f):
    return sp.groebner([f.diff(v) for v in X], *X, order='grevlex',
                       domain=sp.QQ).is_zero_dimensional


def segre_exchange():
    # Antisymmetric coordinate l, symmetric coordinates x,y,z.
    x, y, z = X
    l = sp.Symbol('l')
    m = sp.Matrix([[x, z+l], [z-l, y]])
    return m.subs(l, -l) == m.T, m.det()


if __name__ == '__main__':
    f, d = model()
    print('smooth quartic:', smooth(f), f)
    print('branch:', sp.factor(d), 'discriminant:', sp.discriminant(d, T))
    print('exchange and cone:', segre_exchange())
