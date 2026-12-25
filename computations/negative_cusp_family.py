"""The global quotient hypersurface and its three boundary identifications."""
import sympy as sp

r, t, u, v, p, n = sp.symbols('r t u v p n')
H, V, N, Z = sp.symbols('H V N Z')


def coords(r, t, u, v):
    return (u+v)/(v-u), t*(u*v+r)/(v-u), t*(u*v-r)/(v-u)


def exchange(r, t, p, H, N):
    T = 1/((1-r)**2*t)
    return T, (2*H/t-(1+r)*p)/(1-r), T*((1+r)*H/t-2*r*p)/(1-r), T*N/t


def quotient(p, H, N):
    return p**2, p*H, N


def equation(r, t, V, Z, N):
    return Z**2-V*(N**2+r*t**2*(V-1))


def chart_checks():
    a, b, c = coords(r, t, u, v)
    yield equation(r, t, *quotient(a, b, c))
    for args in ((1/r, r*t, u/r, v/r), (r, t, r/u, r/v)):
        X = quotient(*coords(*args))
        for h, k in zip(X, quotient(a, b, c)):
            yield h-k
    T, A, B, C = exchange(r, t, a, b, c)
    X = coords(r, T, (v-r)/(v-1), (u-r)/(u-1))
    for h, k in zip(X, (A, B, C)):
        yield h-k
    forward = exchange(r, t, p, H, N)
    for h, k in zip(exchange(r, *forward), (t, p, H, N)):
        yield h-k


def pinch(t, p, N):
    kappa = 2*(1-t)/(1+t)
    eta = p-2*N/(1+t)
    return kappa, eta, 4*N/(1+t)**2


def node_checks():
    a, b, c = pinch(t, p, N)
    T, P, HH, NN = exchange(sp.Integer(0), t, p, N, N)
    for h, k in zip(pinch(T, P, NN), (-a, -b, c)):
        yield h-k
    yield NN-HH
    U = -(1+1/t)**2/(-4/t)
    yield a**2-2-(2-4/U)
    R, d, z = sp.symbols('R d z')
    T = -(d-1)**2/(d+1)**2
    x = d**2+1/d**2
    for h, k in zip(pinch(T, z-4*R, -4*T*R),
                    (d+1/d, z-2*(d+1/d)*R, (x-2)*R)):
        yield h-k


def unit_checks():
    q, y, w = 4*N, V-4*Z+4*N**2, 8*Z-16*N**2
    yield w**2-4*y*q**2-64*(Z**2-V*N**2)
    yield w/8+2*(q/4)**2-Z
    yield y+w/2+q**2/4-V
    alpha, beta = N, (1-p)/2+N
    yield (1-beta/alpha)/64-(2*(p-2*N)-2+q)/(64*q)


if __name__ == '__main__':
    for check in (chart_checks, node_checks, unit_checks):
        values = [sp.cancel(f) for f in check()]
        assert not any(values), values
        print(check.__name__, len(values))
