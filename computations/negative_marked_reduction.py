"""An open chart of the marked anticanonical pencil at good reduction."""
from sympy import QQ, Rational, together, cancel, groebner, symbols

d, k, n, q, y, x, p = symbols('d k n q y x p')


def vector():
    f = x+d*n*(x-1)*(x-q)
    return cancel(-f.subs(x, d*(k-y))/d)


def blowup():
    # Small root p'=d p, other root q/(d p).
    def chart(z):
        return cancel((z-p)/(1-d**2*z*p/q))
    v, u, r = (chart(z) for z in (k, k-1, 0))
    return [cancel(r/(v-u)), cancel(v/(v-u)), cancel(v-u)]


def closed(k, ell):
    alpha = ell-k
    a = -k/(64*alpha)
    h = (ell-1)/(64*alpha)
    return a, h, cancel(together(h+a-Rational(1, 64)))


def identities():
    small = p+n*(d*p-1)*(d*p-q)
    alpha, beta, delta = blowup()
    yield cancel(small.subs(d, 0)-p-n*q)
    yield cancel(vector().subs(d, 0)-y+k+n*q)
    yield cancel(alpha.subs(d, 0).subs(p, -q*n)-q*n)
    yield cancel(beta.subs(d, 0).subs(p, -q*n)-k-q*n)
    yield cancel(delta.subs(d, 0)-1)
    a, h, H = closed(k, y)
    yield cancel(64*(y-k)*H+1)
    yield cancel(k-a/H)
    yield cancel(y-k+1/(64*H))
    yield cancel(a-(1-y/(y-k))/64)
    yield cancel(h-(y-1)/(64*(y-k)))


def graph():
    r, u, v = symbols('r u v')
    eqs = [u-d*(k-1), v-d*k, r-d*n]
    basis = groebner(eqs, d, r, u, v, k, n, order='lex', domain=QQ)
    for f in (v-u-d, n*(v-u)-r, k*(v-u)-v):
        assert basis.reduce(f)[1] == 0
    return basis


if __name__ == '__main__':
    eqs = list(identities())
    assert all(eq == 0 for eq in eqs)
    print('Identities:', len(eqs))
    print('Chart basis:', len(graph().polys))
    print('Finite zero:', k+q*n)
