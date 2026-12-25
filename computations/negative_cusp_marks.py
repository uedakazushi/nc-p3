"""Recover the two additional points from the partial sums at the cusps."""
import sympy as sp

T, d, e, m, n, p, r, y = sp.symbols('T d e m n p r y')


def mixed(d, p, r):
    return -4*d/((p+d*r)**2-4*d), -4*d/(p-d*r)**2


def mixed_checks():
    for eps in (1, -1):
        g = (1/y+eps*d*y)**2-2*(eps+1)*d
        yield -4*d/g+4*d*y**2/(1-d*y**2)**2
        a, b = 1, eps/d
        yield (a+d**2*b)-(1+eps/d)*eps*d
    u, v = mixed(d, p, r)
    R = 1/(4*(p*r-1))
    yield u*v/(v-u)+4*R
    yield (u+v)/(v-u)-(2*(p*p+d*d*r*r)/d-4)*R
    yield 1-(d+1)**2/(d-1)**2+4*d/(1-d)**2


def project():
    x, y = 1-T*T, T
    z, w = -x, -y
    X, Y = 1+d*T*T, T
    Z, W = X/d, Y/d
    A, B = x*Z-y*Y-w*W, z*X-y*Y-d**2*w*W
    G = y*W-w*Y/d
    P, L = x*Y-y*X, z*W-w*Z
    R, H = x*W-w*X/d**2, y*Z-z*Y
    return [sp.factor(A-B/d+m*G), sp.factor(P-d*L+n*(R+H/d))]


def separate_checks():
    A, B = project()
    yield A-2/d*(1+m*T**2-d*T**4)
    yield B-2*T*(1+d)*(n/d**2-T**2)
    D = -e**2
    x = (1+e)**2/(1-e)**2
    yield -(x-1)**2/x-16*D/(1+D)**2
    h = n/(D*e)
    for ell, z in ((y, (D*y-1/y)/(2*e)), (n/D**2, (h+1/h)/2)):
        w = e*ell
        yield (1+w)**2/(1-w)**2-(z-1)/(z+1)


if __name__ == '__main__':
    for check in (mixed_checks, separate_checks):
        eq = [sp.cancel(f) for f in check()]
        assert not any(eq)
        print(check.__name__, len(eq))
    print('partial sums:', project())
