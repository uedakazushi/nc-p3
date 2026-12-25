"""Compare the four orthogonal reflections with the two geometric changes."""
from itertools import product
from math import gcd, lcm

from reflection_isogeny import axes


def twists(order, second=1):
    """Compute period matches in E[N]/<eta>, delta of given order on axis one."""
    n = lcm(order, 4)
    step = n//order
    m = gcd(2*step, n)
    delta = step, 0
    d = 0, second*(n//2)
    bundle = step, d[1]
    points = ((0, 0),)*6 + (d, d)
    const, _ = axes(-1)
    sets = [tuple(i for i, a in enumerate(r) if a == 1) for r in const]

    def reduced(pair):
        return pair[0] % m, pair[1] % n

    def sub(x, y):
        return x[0]-y[0], x[1]-y[1]

    def period(p, b, subset):
        return reduced(sub(tuple(sum(p[i][j] for i in subset)
                                 for j in range(2)), b))

    def key(p, b):
        return (tuple(reduced(sub(a, p[0])) for a in p[1:]),
                period(p, b, range(4)))

    orbit = set()
    for choices in product((False, True), repeat=4):
        p = list(points)
        for chosen, indices in zip(choices, sets):
            if chosen:
                value = period(p, bundle, indices)
                for i in indices:
                    p[i] = sub(p[i], value)
        orbit.add(key(p, bundle))

    actual, predicted = set(), set()
    for xi in product(range(0, n, n//4), repeat=2):
        p = [a if i % 2 == 0 else sub(a, (-xi[0], -xi[1]))
             for i, a in enumerate(points)]
        for t in product(range(0, n, n//2), repeat=2):
            if key(p, sub(bundle, t)) in orbit:
                actual.add((xi, t))
            if (reduced(xi) in [(0, 0), reduced(delta)]
                    and reduced(t) == (0, 0)):
                predicted.add((xi, t))
    return actual, predicted


if __name__ == "__main__":
    for order in range(3, 17):
        a, b = twists(order)
        print(order, len(a), a == b)
