"""Segre cubic coordinates and the residual intersection determined by a septad."""
import sympy as sp

V = sp.symbols('A B C D E')
A, B, C, D, E = V
G = (A*E-B*D)*(C-D)+B*(A-D)*(D-E)


def pairings(labels):
    if not labels:
        yield []
        return
    i, *tail = labels
    for j in tail:
        for m in pairings([k for k in tail if k != j]):
            yield [(i, j)]+m


MATCH = list(pairings(list(range(6))))


def brackets(pts, pairs):
    return sp.prod(pts[i][0]*pts[j][1]-pts[i][1]*pts[j][0] for i, j in pairs)


def segre(pts):
    def m(label):
        return brackets(pts, [(int(i)-1, int(j)-1) for i, j in zip(label[::2], label[1::2])])
    return sp.Matrix([m('132546'), m('132456'), m('142356')-m('162534'),
                      -m('162534'), -m('162435')])


def cubic(v):
    return G.subs(dict(zip(V, v))).expand()


def relation(roots, a, b):
    def lift(h):
        pts = [(t, t*t-h) for t in roots]+[(0, 1)]
        return sp.Matrix([brackets(pts, m) for m in MATCH])
    s = sp.prod(roots)/(a*b)
    diag = [(1, t) for t in roots]+[(1, s)]
    z = sp.Matrix([brackets(diag, m) for m in MATCH])
    return (lift(a)/a-lift(b)/b-(b-a)*z).applyfunc(sp.cancel)


def example():
    roots = [-3, 1, 2, 4, 5]
    a, b = 7, 11
    u, v = [segre([(t, t*t-h) for t in roots]+[(0, 1)]) for h in (a, b)]
    w = segre([(1, t) for t in roots]+[(1, sp.Rational(sp.prod(roots), a*b))])
    t = sp.Symbol('r')
    return sp.Matrix.hstack(u, v, w).rank(), sp.factor(cubic(u+t*v))


if __name__ == '__main__':
    print('rank and cubic on line:', example())
