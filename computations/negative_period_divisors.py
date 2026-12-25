"""The two incidence sections and the two period-one boundary equations."""
import sympy as sp
if __package__:
    from .negative_cusp_family import coords, exchange, quotient
else:
    from negative_cusp_family import coords, exchange, quotient

r, t, p, N = sp.symbols('r t p N')
d, a, b, u, v = sp.symbols('d a b u v')


def incidence(r, t, p):
    n = t*((1-r)*p+1+r)/2
    z = t*p*((1+r)*p+1-r)/2
    return p**2, z, n


def checks():
    h = (v+1)/(v-1)
    for e, f in zip(quotient(*coords(r, t, sp.Integer(1), v)), incidence(r, t, h)):
        yield e-f
    for e, f in zip(incidence(r, t, p), incidence(1/r, r*t, -p)):
        yield e-f
    T, q, H, n = exchange(r, t, sp.Integer(1), N, N)
    for e, f in zip(quotient(q, H, n), incidence(r, T, q)):
        yield e-f
    # Harmonic coordinates on the stable side.
    J, U = (a+b)/(a-b), -1/(a-b)**2
    yield (J-1)**2+4*U-4*(b**2-1)/(a-b)**2
    # Nodal coordinates on the mixed side.
    R = 1/(4*(u*v-1))
    z = 2*(u**2+d**2*v**2)*R/d
    h = z-4*R
    yield (u-d*v)**2-d*(h-1)/(2*R)
    yield (u+d*v)**2-d*(h+1+8*R)/(2*R)
    A = ((d**2+1)/(d**2-1))**2
    C = ((u**2+d**2*v**2)/(d**2-1))**2
    yield (d**2-1)**2*(C-(A-1)*(u*v)**2)-(u**2-d**2*v**2)**2


if __name__ == '__main__':
    eq = [sp.cancel(g) for g in checks()]
    assert not any(eq)
    print('identities:', len(eq))
    for cusp in (0, 1):
        print('incidence:', cusp, tuple(sp.factor(g) for g in incidence(cusp, t, p)))
