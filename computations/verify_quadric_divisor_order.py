"""Check the rank order and every one-parameter cover over QQ[t]."""
from itertools import combinations

import sympy as s

x, y, z, w, t = s.symbols("x y z w t")
variables = (x, y, z, w)


def label(d, j, r):
    return f"{d}{j}{r}"


def ranks(a):
    d, j, r = map(int, a)
    return d, d+j, d+2*j+r


def less(a, b):
    return a != b and all(i <= j for i, j in zip(ranks(a), ranks(b)))


def all_nonzero(m, k):
    # Higher minors vanish identically, the maximal gcd has no nonzero root.
    assert m.rank() == k
    if k:
        minors = [m.extract(i, j).det() for i in combinations(range(m.rows), k)
                  for j in combinations(range(m.cols), k)]
        g = s.Poly(s.gcd_list(minors), t)
        assert not g.is_zero and len(g.terms()) == 1


def main():
    assert __debug__
    nodes = {label(d, j, r) for d in (0, 1)
             for j in range(3-d) for r in range(3-j)}
    covers = {(a, b) for a in nodes for b in nodes if less(b, a)
              and not any(less(b, c) and less(c, a) for c in nodes)}
    paths = {
        ("010", "002"): (z+t*x)*w,
        ("020", "011"): x*z+w**2+t*y*w,
        ("100", "001"): (z+t*x)**2,
        ("101", "010"): x*z+t*x**2,
        ("102", "011"): x*z+w**2+t*x**2,
        ("110", "102"): x**2+z*w+t*y*z,
        ("111", "020"): x*z+y*w+t*x**2,
    }
    for a in nodes:
        d, j, r = map(int, a)
        if not r:
            continue
        base = d*x*x + (y if d else x)*z*j
        q = base + (z*z if r == 2 else 0) + t*w*w
        paths[a, label(d, j, r-1)] = q
    assert set(paths) == covers
    for (a, b), q in paths.items():
        m = s.hessian(q, variables)/2
        for part, r, u in zip((m[:2, :2], m[:2, :], m), ranks(a), ranks(b)):
            all_nonzero(part, r)
            assert part.subs(t, 0).rank() == u
        assert s.expand((m[:2, :2]+s.Matrix([[0, 1], [-1, 0]])).det()) == 1
    print("PASS", len(nodes), "rank triples,", len(covers), "covers, all t != 0 and t = 0")


if __name__ == "__main__":
    main()
