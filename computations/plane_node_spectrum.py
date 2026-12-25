"""Separate the six unordered pairs by the trace of squared multipliers."""
from itertools import permutations
from math import prod
from plane_node_degree import fiber, P, WEIGHTS


def jacobian(u, weights=WEIGHTS):
    """The first four indices in the chart with last point one."""
    rows = []
    for i, a in enumerate(u[:4]):
        diag = sum(-2*b/(a*a-b*b) for b in u if a != b)
        rows.append([weights[i]*(diag if a == b else 2*a/(a*a-b*b))
                     for b in u[:4]])
    value = 0
    for p in permutations(range(4)):
        inversions = sum(x > y for i, x in enumerate(p) for y in p[i+1:])
        value += (-1)**inversions*prod(rows[i][p[i]] for i in range(4))
    return value


def traces(ring, u):
    z = ring.gen()
    f = prod(z-a for a in u)
    n = ring([-f[0], 0, -f[2], 0, -f[4]])
    d = ring([f[1], 0, f[3], 0, f[5]])

    def compose(h):
        return sum((n**i*d**(4-i)*h[i] for i in (0, 2, 4)), ring.zero())

    numerator, denominator = compose(n), compose(d)
    h = (z*denominator-numerator).monic()
    assert h.degree() == 17 and h.is_squarefree()
    multiplier = ((numerator.derivative()-z*denominator.derivative())*
                  denominator.inverse_mod(h)) % h
    return tuple(((multiplier**i*h.derivative()) % h)[16] for i in (1, 2))


def separate():
    ring, points = fiber()
    z = ring.gen()
    assert all(not jacobian(u).is_zero() for u in points)
    trace_pairs = [traces(ring, u) for u in points]
    first = {x for x, _ in trace_pairs}
    second = {x for _, x in trace_pairs}
    assert len(first) == 1 and len(second) == 6
    assert all(sum(x == value for _, x in trace_pairs) == 4 for value in second)
    polynomial = prod(z-x for x in second)
    return (int(next(iter(first))), [int(c) for c in polynomial],
            sorted(int(x) for x in second if x**P == x))


if __name__ == "__main__":
    print("fixed point indices", WEIGHTS)
    print("common first trace, sextic (constant first), rational values", separate())
