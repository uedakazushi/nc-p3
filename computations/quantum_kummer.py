"""The exceptional branch curves on Km(E x E) from addition and subtraction."""
from itertools import product

E2 = tuple(product(range(0, 4, 2), repeat=2))
E4 = tuple(product(range(4), repeat=2))
O = (0, 0)


def add(p, q, sign=1):
    return tuple((a+sign*b) % 4 for a, b in zip(p, q))


def separate(p, q):
    return p not in E2 and q not in E2 and p not in (q, add(O, q, -1))


def branch():
    orders = {}
    for h, k in product(E2, repeat=2):
        pole = h == O or k == O
        difference = -1 if pole else int(h == k)
        orders[h, k] = difference+(-3 if h == O else 1)
    return {key for key, degree in orders.items() if degree % 2}


def fibres():
    f = {pair: [] for pair in product(E2, repeat=2)}
    for p, q in product(E4, repeat=2):
        s, t = add(p, q), add(p, q, -1)
        if s in E2 and t in E2:
            f[s, t].append((p, q))
    return f


if __name__ == '__main__':
    data = fibres()
    print('fibre sizes:', {len(v) for v in data.values()})
    print('six branch nodes:', sorted(branch()))
    print('agreement:', all(separate(p, q) == (key in branch())
                            for key, v in data.items() for p, q in v))
