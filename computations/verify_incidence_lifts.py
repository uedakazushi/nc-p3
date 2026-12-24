"""The projection, the norm condition, and all ordinary lifts for both planes."""
import sympy as sp

from finite_rank_recognition import recognize
from incidence_charts import window
from incidence_lifts import conic, lift_data, ordinary, plane, quadric
from negative_descent import _window, describe
from verify_negative_shift_planes import A, B, X, Y, J, z


def identities():
    p, q, t, u, v, w, eta, s, n, k = sp.symbols('p q t u v w eta s n k')
    for maps, root in [(A, X), (B, Y)]:
        for g in maps:
            assert g.subs(root, -root) == -J*g
    d = ((z-1)*p**2-z*q*q+t*t)/(4*z)
    d2 = (-z*(z-1)*p**2-z*q*q+t*t)/(4*z)
    assert sp.cancel((-z*d2/(z-1)).subs({z: 1/z, t: -t/z}, simultaneous=True)
                     - d/(z-1)) == 0
    H = (z-1)**2*p*p-(z+1)*(z*q*q+t*t)
    assert sp.expand(4*z*d*(z-1)-2*z*(q*q+t*t)-H) == 0
    section = (4*z*d).subs({p: 1, q: 1+s*u, t: 1+s*v})-4*z*(z-1)*eta*(s*w)**2
    length = 2*(z*u-v)/(v*v-z*u*u-4*z*(z-1)*eta*w*w)
    assert sp.cancel(section.subs(s, length)) == 0
    slope = 2*(2*eta*v*k-t)/(1-2*eta*k*k)
    assert sp.cancel((t+slope)**2-2*eta*(v+k*slope)**2-t*t+2*eta*v*v) == 0
    assert sp.cancel(H.subs({p: n*(z+1)/(z-1), q: 1})
                     .subs(z, (t*t-n*n)/(n*n-1))) == 0


def examples():
    for label, eta, delta, expected, point in [
        ('C', 1, 1, (2, 1, 1, 3), quadric(2, 1, 0, 2, 1)),
        ('C', 6, sp.Rational(3, 8), (2, 1, 1, 2), quadric(2, 6, 0, 1, sp.Rational(1, 4))),
        ('CW', 1, sp.Rational(1, 25), (26, sp.Rational(9, 5), 1, 7),
         conic(1, (1, 1), sp.Rational(2, 3), sp.Rational(5, 3))),
        ('CW', 13, 13, (2, 9, 1, 5), conic(13, (-5, 1), 0, 3)),
    ]:
        coords, x = point
        assert coords == expected and eta*x*x == delta
        key = None
        for second in [False, True]:
            values = plane(*coords, second=second)
            data = describe(values)
            assert data['geometric_period'] == 1 and data['walsh'] == (label == 'CW')
            assert key in (None, data['key'])
            key = data['key']
            assert lift_data(values)[0] == delta
            maps = {}
            for bits, shift, edge in ordinary(values):
                assert edge.shape == (16, 6) and edge.rank() == 6
                g = shift[0]
                maps[bits] = g/next(x for x in g if x)
                if eta == 1:
                    frames = [sp.eye(4)]
                    for h in shift[:3]:
                        frames.append(h*frames[-1])
                    top = _window(values, *frames)
                    w = window(edge)
                    assert w == top or w == -top
                    assert recognize(w, as_only=True) is True
            assert len(set(tuple(m) for m in maps.values())) == 4
            if eta != 1:
                for (j, k), g in maps.items():
                    assert g.xreplace({sp.sqrt(eta): -sp.sqrt(eta)}) == maps[j ^ 1, k]
            print(label, 'B' if second else 'A', 'delta', delta, 'degree',
                  1 if eta == 1 else 2, 'four lifts', flush=True)


if __name__ == '__main__':
    identities()
    examples()
