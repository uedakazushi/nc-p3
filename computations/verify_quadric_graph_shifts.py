"""Check the two singular quadric graphs and their ordinary lifts."""
from functools import lru_cache
from itertools import product
import sympy as s

I = range(4)
WORDS = list(product(I, repeat=4))


@lru_cache(None)
def trace(word, cone, h=0):
    """Coefficient of hXYZW modulo h^2, XY+YX=h, Z^2=cone*h."""
    if h > 1:
        return 0
    for i, (a, b) in enumerate(zip(word, word[1:])):
        if a < b:
            continue
        left, right = word[:i], word[i+2:]
        if a == b:
            return cone*trace(left+right, cone, h+1) if a == 2 else 0
        out = -trace(left+(b, a)+right, cone, h)
        if (a, b) == (1, 0):
            out += trace(left+right, cone, h+1)
        return out
    return int(h == 1 and word == tuple(I))


def tensor(cone, sign):
    def value(w):
        return (trace((0, 1)+w, cone) - trace((1, 0)+w, cone)
                + 2*sign*trace((2, 3)+w, cone))
    return {w: value(w) for w in WORDS}


def check_relations(w, cone):
    for j in range(3):
        for a, b in product(I, repeat=2):
            def entry(i, k):
                v = (a, b)
                return w[v[:j]+(i, k)+v[j:]]
            m = s.Matrix(4, 4, entry)
            assert m[:2, 2:]+m[2:, :2].T == s.zeros(2)
            assert m[0, 0] == m[1, 1] == m[3, 3] == m[2, 3]+m[3, 2] == 0
            assert m[2, 2] == cone*(m[0, 1]+m[1, 0])
            assert m[2, 3] == (-1)**(j+1)*(m[0, 1]-m[1, 0])/s.Integer(2)
    assert s.Matrix(16, 16, [w[v] for v in WORDS]).rank() == 6


def apply(w, mats):
    result = w
    for j, m in enumerate(mats):
        old = result
        result = {v: sum(m[v[j], k]*old[v[:j]+(k,)+v[j+1:]] for k in I)
                  for v in WORDS}
    return result


def check_cone(cone):
    w0, w1 = tensor(cone, -1), tensor(cone, 1)
    check_relations(w0, cone)
    for v in WORDS:
        assert w0[v] == (1 if v[0] < 2 else -1)*w1[v[1:]+v[:1]]
    t, u, a, b, c = s.symbols("t u a b c", nonzero=True)
    for delta in (1, -1):
        p = s.diag(t, 1/t) if delta == 1 else s.Matrix([[0, 1], [1, 0]])
        q = (s.Matrix([[1, u], [0, -delta]]) if cone else
             s.Matrix([[a, b], [c, (b*c-delta)/a]]))
        # Dense chart on the determinant hypersurface, hence polynomial identity.
        g = s.diag(p, q)
        moved = apply(w1, [g]*4)
        assert all(s.expand(moved[v]+delta*w0[v]) == 0 for v in WORDS)
        # Also check the cyclic formula directly, with nonsemisimple examples.
        q0 = s.Matrix([[1, 3], [0, -delta]])
        g0 = s.diag(p.subs(t, 2), q0)
        ordinary = apply(w0, [g0**(-i) for i in I])
        nu = delta*s.diag(1, 1, -1, -1)*g0**4
        rotated = apply({v: ordinary[v[1:]+v[:1]] for v in WORDS},
                        [nu]+[s.eye(4)]*3)
        assert all(ordinary[v] == -rotated[v] for v in WORDS)


def counts(n):
    # Exponents modulo 8n. First line of the two-plane table.
    m = 8*n
    reps = {min(((i*t+4*n*k) % m, (j*v+2*n*(1-j)+4*n*k) % m)
                for i, j, k in product((1, -1), (1, -1), range(2)))
            for t in range(0, m, 2) for v in range(n % 2, m, 2)}
    extra = {min(i, -i % (2*n)) for i in range(2*n)} if n % 2 == 0 else set()
    assert len(reps)+len(extra) == 2*n*n+n+2*(n+1)*(1-n%2)
    if n % 2 == 0:
        assert len({min(i, -i % (4*n)) for i in range(4*n)})+1 == 2*n+2


if __name__ == "__main__":
    assert __debug__
    for e in (0, 1):
        check_cone(e)
    for n in range(1, 25):
        counts(n)
    print("PASS 256 words, two singular graphs, Laurent identities, orders through 24")
