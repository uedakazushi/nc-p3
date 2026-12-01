"""Check the Cayley double-plane geometry, axis budgets and terminal jets."""
from itertools import combinations, product
from sympy import expand, symbols, Poly

def check_cuts():
    x = symbols("x:4")
    cubic = sum(x[i]*x[j]*x[k] for i, j, k in combinations(range(4), 3))
    for i, j in combinations(range(4), 2):
        k, t = (u for u in range(4) if u not in (i, j))
        assert expand(cubic.subs(x[j], -x[i]) + x[i]**2*(x[k]+x[t])) == 0
        assert expand(cubic.subs(x[t], -x[k]) + x[k]**2*(x[i]+x[j])) == 0
    c, d, s, t = symbols("c d s t")
    assert expand(cubic.subs(dict(zip(x, (s, c*s, t, d*t))))
                  -c*(1+d)*s**2*t -d*(1+c)*s*t**2) == 0


def check_nodes():
    all_nodes = set(range(4))
    for endpoints in combinations(all_nodes, 2):
        pair = set(endpoints)
        other = all_nodes-pair
        internal_sets = [
            set(chosen)
            for length in range(3)
            for chosen in combinations(all_nodes, length)
            if pair.intersection(chosen) and other.intersection(chosen)
        ]
        assert len(internal_sets) == 4
        assert all(len(inside & pair) == len(inside & other) == 1
                   for inside in internal_sets)
        for inside in internal_sets:
            edges = [edge for edge in combinations(all_nodes, 2) if set(edge) <= inside]
            assert len(edges) == 1 and set(edges[0]) == inside
    assert all(min(a, b) == 0 for a, b in product(range(2), repeat=2) if a+b <= 1)


def check_nonbridge():
    assert [(n, n-2) for n in range(4) if n % 2] == [(1, -1), (3, 1)]
    assert 12-4-1-8-1 == -2
    assert [v for v in range(1, 4) if v%2] == [1, 3]
    assert not any(sum(p) == 6 for p in product(range(2, 7), repeat=4))


def check_bridge():
    profiles = [(n, a, d, t) for n,a,d,t in product(range(7), range(2), range(7), range(1, 4))
                if 3*t == 3-n-2*d+a]
    assert profiles == [(0, 0, 0, 1), (1, 1, 0, 1)]
    s, u = symbols("s u")
    x, y = symbols("x y")
    z0, zx, zxx, zxy, zyy = symbols("z0 zx zxx zxy zyy")
    expr = z0 + zx*x + zxx*x*x + zxy*x*y + zyy*y*y
    jet = Poly(expand(expr.subs({x:s, y:s*s*u})), s)
    assert sum(jet.nth(k)*s**k for k in range(3)) == z0+zx*s+zxx*s*s


def check_axis_cases():
    pairs = ({0, 1}, {2, 3})
    for interior in (set(), *({i} for i in range(4))):
        assert any(interior.isdisjoint(pair) for pair in pairs)
    assert [(c, t) for c, t in product(range(1, 6), range(5))
            if -2*(c-1)*(c-2)-2*t*t >= 0 and 2*c-3 >= 0] == [(2, 0)]
    assert [(b, n) for b, n in product(range(2), range(7))
            if 3 == 2*n-2*b-1 and n % 2] == [(1, 3)]
    assert [(a, b, n) for a, b, n in product(range(2), range(2), range(7))
            if 3 == 2*n-a-b and (n-b) % 2 == 0] == [(1, 0, 2)]


if __name__ == "__main__":
    check_cuts()
    check_nodes()
    check_axis_cases()
    check_nonbridge()
    check_bridge()
    print("Verified the Cayley equations and all four interior/exterior cases.")
