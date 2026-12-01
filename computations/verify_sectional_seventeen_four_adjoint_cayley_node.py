"""Check Cayley edge directions, residual conics and the two axis degrees."""

from itertools import combinations, permutations, product

from sympy import expand, symbols


def check_cayley():
    x = symbols("x:4")
    s, t, u, v, w, a, b, z = symbols("s t u v w a b z")
    cubic = sum(x[i] * x[j] * x[k] for i, j, k in combinations(range(4), 3))
    for pivot in range(4):
        others = [i for i in range(4) if i != pivot]
        line = {x[pivot]: s, **dict(zip((x[i] for i in others), (t*u, t*v, t*w)))}
        restriction = expand(cubic.subs(line))
        assert restriction == expand(s*t**2*(u*v + u*w + v*w) + t**3*u*v*w)
        for first, second, zero in permutations((u, v, w)):
            assert (u*v + u*w + v*w).subs(zero, 0) == first*second
    for i, j in combinations(range(4), 2):
        k, ell = (idx for idx in range(4) if idx not in (i, j))
        residual = (a+b)*x[i]*x[j] + a*b*z*(x[i] + x[j])
        assert expand(cubic.subs({x[k]: a*z, x[ell]: b*z}) - z*residual) == 0
        for e, f in ((i, j), (j, i)):
            assert residual.subs({x[e]: 1, x[f]: 0, z: 0}) == 0


def check_axis_degrees():
    profiles = [
        (a, b, n) for a, b, n in product(range(2), range(2), range(5))
        if 2*n - 3*a - b == 3
    ]
    assert profiles == [(0, 1, 2), (1, 0, 3)]
    pairs = [
        (p, q) for p, q in product(profiles, repeat=2)
        if p[0]+q[0] <= 1 and p[1]+q[1] <= 1
    ]
    assert len(pairs) == 2 and all({p[2], q[2]} == {2, 3} for p, q in pairs)


if __name__ == "__main__":
    check_cayley()
    check_axis_degrees()
    print("PASS: four node direction cones, six residual conic pencils, axis degrees (2,3)")
