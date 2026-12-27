"""Exact computations for the two marked projections of the bielliptic septic component Bi_7."""
from collections import defaultdict
from functools import cache
from itertools import product

import sympy as sp

R, S, H, F, G, D, lam = sp.symbols('R S H F G D lam')
# Every coefficient is a commuting expression of even degree. The sign in xr
# is fixed by the starting vertex of the adjacent pair, including its prefix.
rules = {'sr': {'rs': 1}, 'hr': {'rh': 1}, 'hs': {'sh': 1},
         'rr': {'': R}, 'ss': {'': S}, 'hh': {'': H, 'rs': -lam},
         'xx': {'': D}, 'xs': {'sx': -1, '': G}}


def row(m):
    out = {a: sp.expand(b) for a, b in m.items()}
    return {a: b for a, b in out.items() if b != 0}


def pairs(p, w):
    for i in range(len(w)-1):
        a = w[i:i+2]
        if a == 'xr':
            yield i, {'rx': 1, '': (-1)**(i+p)*F}
        elif a in rules:
            yield i, rules[a]


def step(p, w, i, replacements):
    result = defaultdict(int)
    for u, scalar in replacements.items():
        for v, a in normal(p, w[:i]+u+w[i+2:]).items():
            result[v] += a*scalar
    return row(result)


@cache
def normal(p, w):
    for i, repl in pairs(p, w):
        return step(p, w, i, repl)
    return {w: sp.Integer(1)}


def multiply(p, a, b):
    out = defaultdict(int)
    for v, x in a.items():
        for w, y in b.items():
            for u, t in normal(p, v+w).items():
                out[u] += x*y*t
    return row(out)


def quartic(p):
    e = (-1)**p
    return {'xhxh': 1, 'hxhx': 1, 'rx': lam*G, 'sx': -e*lam*F,
            '': e*lam*F*G}


def central():
    for p in (0, 1):
        counts = 0
        for letters in product('rshx', repeat=3):
            w = ''.join(letters)
            variants = list(pairs(p, w))
            if len(variants) == 2:
                assert step(p, w, *variants[0]) == step(p, w, *variants[1])
                counts += 1
        for u in 'rshx':
            assert multiply(p, quartic(p), {u: 1}) == multiply(p, {u: 1}, quartic(1-p))
        # X = x - U, with U = EFr/2R + Gs/2S and E=e0-e1.
        def shift(j):
            return {'x': 1, 'r': -(-1)**j*F/(2*R), 's': -G/(2*S)}
        h = {'h': 1}
        assert multiply(p, shift(p), shift(1-p)) == {'': D+F**2/(4*R)-G**2/(4*S)}
        l = multiply(p, shift(p), h)
        r = multiply(p, h, shift(1-p))
        a, b = multiply(p, l, l), multiply(p, r, r)
        b[''] = b.get('', 0)+H*(F**2/(2*R)+G**2/(2*S))
        assert row({k: a.get(k, 0)+b.get(k, 0) for k in a.keys() | b.keys()}) == quartic(p)
        print('Vertex', p, 'cubic ambiguities', counts, 'centrality and shift verified')
    z = sp.Symbol('z')
    assert sp.expand((1+z)**3*sum(z**j for j in range(4))*(1-z)**4
                     -(1-z**2)**3*(1-z**4)) == 0


def quadrics():
    r, s, h, x, y, a, b = sp.symbols('r s h x y a b')
    f, p, g, q, d, e, t = sp.symbols('f p g q d e t')
    F0, G0, D0 = f*S+p*H, g*R+q*H, d*R+e*S+t*H
    # Vanishing of the residual three coefficients characterizes a split
    # quadric whose restriction to the secant line is nonzero.
    u = r*(x-y)-F0
    v = s*(x+y)-G0
    w = x*y-D0
    m = (x+a*r+b*s)*(y-a*r+b*s)
    rem = (d+b*g-a**2)*R+(e-a*f+b**2)*S+(t-a*p+b*q)*H
    assert sp.expand((m-(w-a*u+b*v)-rem).subs({R: r**2, S: s**2})) == 0
    # Changing the polar plane by adding members of the pencil.
    X, Y = x-a*r+b*s, y+a*r+b*s
    assert sp.expand(r*(X-Y)-u-F0+2*a*r**2) == 0
    assert sp.expand(s*(X+Y)-v-G0-2*b*s**2) == 0
    assert sp.expand(X*Y-(w+a*u+b*v)-D0-a*F0-b*G0+a**2*r**2-b**2*s**2) == 0
    # Simultaneous multiplication by a and b on 1, a, b, ab.
    A = sp.Matrix([[0, d, 0, -e*g], [1, 0, 0, f*g], [0, g, 0, d], [0, 0, 1, 0]])
    B = sp.Matrix([[0, 0, -e, d*f], [0, 0, f, -e], [1, 0, 0, f*g], [0, 1, 0, 0]])
    I = sp.eye(4)
    assert A*B == B*A
    assert A*A == d*I+g*B and B*B == -e*I+f*A
    det = sp.expand((t*I-p*A+q*B).det())
    # Swapping x and y in the marked net negates F.
    assert sp.expand(det-det.xreplace({f: -f, p: -p})) == 0
    print('Polar plane, reducible net and four-dimensional norm verified')
    return det



def models():
    from septic_inverse import ordered_edge, orbit_key, recover
    from septic_category import category, kernel, key, project
    from verify_septic_twist_classes import DELTA, V
    # The common Bell point, a second point with a reducible member, and
    # three cases with one or two different ordered lifts.
    for z in [(0,0,0,0,0,0,1,0), (0,0,1,0,0,0,1,0),
              (1,1,2,3,5,7,11,13), (0,1,0,1,3,5,2,0), (2,1,1,0,0,3,5,7)]:
        delta = DELTA.as_expr().subs(dict(zip(V, z, strict=True)))
        assert delta != 0
        a = ordered_edge(z)
        net, pts = project(z)
        assert sp.Matrix.hstack(kernel(net, pts), a).rank() == 6
        c = key(a)
        assert c == category(net, pts)
        assert orbit_key(z) == orbit_key(recover(a).values)
        # Nontrivial change in the canonical projective space, a different
        # basis of the net, and interchange of the two marked points.
        g = sp.eye(5)
        for i in range(5):
            g[i, :] += (i+1)*g[(i+1) % 5, :]
        n = [g.T*b*g for b in net]
        n = [n[1]+3*n[0], n[2]-n[1], n[0]]
        t = [g.inv()*x for x in reversed(pts)]
        assert category(n, t) == c
        print('Marked net', z, 'norm', delta, 'ordered classes', len(c))


if __name__ == '__main__':
    central()
    quadrics()
    models()
