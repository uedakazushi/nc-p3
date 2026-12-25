"""Level-four checks of simultaneous specializations on two exchanged quartics."""

from itertools import product


def times(k, x):
    return tuple((k*a) % 4 for a in x)


def span(n, rows):
    result = {(0,)*n}
    for row in rows:
        result = {tuple((a+k*b) % 4 for a, b in zip(v, row))
                  for v in result for k in range(4)}
    return frozenset(result)


def phi(x):
    # M/Psi(M') is the first block, M'/Phi(M) the second.
    n = len(x)//2
    return x[:n] + times(2, x[n:])


def psi(x):
    n = len(x)//2
    return times(2, x[:n]) + x[n:]


def compatible(w, other):
    return all(phi(v) in other for v in w) and all(psi(v) in w for v in other)


def quotient_order(x, w):
    return next(k for k in (1, 2, 4) if times(k, x) in w)


def binary(space):
    return frozenset(tuple(v % 2 for v in row) for row in space)


def sample(m, other):
    # Preserve two independent generators in each of the two quotient spaces.
    z = (1, 2 if other == 2 else 0, 0, 0)
    zp = (0, 0, 1, 2 if m == 2 else 0)
    w, wp = [], []
    if m != 4:
        w.append(psi(zp))
        wp.append(zp)
    if other != 4:
        w.append(z)
        wp.append(phi(z))
    return span(4, w), span(4, wp)


def orders(w, wp):
    return (quotient_order(psi((0, 0, 1, 0)), w), quotient_order(phi((1, 0, 0, 0)), wp))


def lines(n):
    return {span(n, [x]) for x in product(range(4), repeat=n) if any(v % 2 for v in x)}


def line_pairs(n):
    spaces = lines(n)
    return [(x, y) for x, y in product(spaces, repeat=2) if compatible(x, y)]


if __name__ == '__main__':
    print('orders:', [orders(*sample(*p)) for p in product((1, 2, 4), repeat=2)])
    print('compatible line pairs:', [len(line_pairs(n)) for n in (2, 4)])
