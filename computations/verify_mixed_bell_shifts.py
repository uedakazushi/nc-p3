"""All nonzero parameters over Q(i). Monomial shifts in the harmonic six-line component H_6."""
from itertools import product
import sympy as sp

from verify_c_ore_bell_boundary import bell_curve, words

i = sp.I
a, curve = bell_curve()
W = dict(zip(words, curve))
R = range(4)
u, v = sp.symbols('u v', nonzero=True)


def verify_table():
    for b, s in ((1, 1), (2, -1)):
        expected = [[0, i*a, -1, 1], [-1, 0, s, -s],
                    [s, -s, 0, 1], [-1, 1, i/a, 0]]
        for j, k in product(R, repeat=2):
            if j != k:
                q = tuple(0 if t == j else 3 if t == k else b for t in R)
                assert sp.cancel(W[q]-expected[j][k]) == 0
    assert not any(x.has(sp.Float) for x in curve)
    assert sum(x != 0 for x in curve) == 24


def monomial(p, h):
    return sp.eye(4)[:, list(p)]*sp.diag(*h)


def top_action(matrices, value, shift):
    for q in words:
        w = W[q].subs(a, value)
        image = [None]*4
        for j in R:
            col = matrices[j][:, q[j]]
            k, = [k for k in R if col[k]]
            image[(j+shift) % 4] = k
            w *= col[k]
        assert sp.cancel(w-(-1)**shift*W[tuple(image)].subs(a, value)) == 0


def ratio(p, j, k):
    q = tuple(0 if t == j else 3 if t == k else 1 for t in R)
    return W[tuple(p[b] for b in q)]/W[q]


def rotation(t):
    return [sp.eye(4), sp.diag(1, 1, 1, -i/t), sp.eye(4), sp.diag(i*t, -1, 1, 1)]


def fourth(matrices):
    return sp.simplify(matrices[3]*matrices[2]*matrices[1]*matrices[0]/(u*v))


def main():
    verify_table()
    top_action(rotation(a), a, 1)
    for perm, expected in [([0, 1, 2, 3], 1), ([0, 2, 1, 3], -1),
                           ([3, 1, 2, 0], -1/a**2), ([3, 2, 1, 0], 1/a**2)]:
        r = ratio(perm, 0, 1)*ratio(perm, 2, 3)/(ratio(perm, 0, 3)*ratio(perm, 2, 1))
        assert sp.cancel(r-expected) == 0
    w = u*v
    for e in (1, -1):
        d = sp.diag(u, 1, e, v)
        assert fourth([d*x for x in rotation(a)]) == sp.diag(i*a*u**4, -1, 1, -i*v**4/a)/w
        for t in (i, sp.Integer(1)):
            if t == i:
                perm = [3, 1, 2, 0]
                h = [[1, 1, i, 1], [1, 1, -i, 1], [-1, 1, i, -1], [-1, 1, -i, -1]]
                tau, c = sp.diag(v, 1, e, u), sp.diag(1, 1, -1, 1)
                nu = sp.diag(-w, -1/w, 1/w, -w)
            else:
                perm = [3, 2, 1, 0]
                h = [[1, 1, -i, 1], [1, 1, i, -1], [-i, 1, -i, i], [-1, -i, 1, -1]]
                tau, c = sp.diag(e*v, 1, e, e*u), sp.diag(1, 1, -1, -1)
                nu = sp.diag(-w, i/w, -i/w, w)
            p = [monomial(perm, row) for row in h]
            top_action(p, t, 0)
            S = rotation(t)
            for j in R:
                x = p[j]*d*p[j].inv()
                assert x == tau*x[1, 1]
                y = p[(j+1) % 4]*S[j]*p[j].inv()*S[j].inv()
                assert y == c*y[1, 1]
            assert fourth([d*p[(j+1) % 4]*S[j] for j in R]) == nu
    print("All 256 entries, four cross ratios, rotation, both extra symmetries, conjugation and fourth powers.")


if __name__ == '__main__':
    main()
