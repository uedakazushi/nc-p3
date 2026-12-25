"""The two moving axes and their constant roots in the reflection octad."""
from collections import Counter
from itertools import combinations, permutations

# Doubled roots. A period has coefficients of x, y, t, ell.
def octad_roots():
    for i, j in permutations(range(8), 2):
        v = tuple(int(k == i)-int(k == j) for k in range(8))
        yield tuple(2*u for u in v), v, 0
    for indices in combinations(range(8), 4):
        v = tuple(int(i in indices) for i in range(8))
        yield tuple(2*u-1 for u in v), v, 1


def period(v, b):
    x, y = [sum(v[i:i+2])-sum(v[i+2:i+4]) for i in (0, 4)]
    return x, y, sum(v[1::2]) % 2, b % 2


def dot(v, w):
    return sum(a*b for a, b in zip(v, w))


def constants():
    return {r: (t, l) for r, v, b in octad_roots()
            for x, y, t, l in [period(v, b)] if x == y == 0}


def reflected(r, s):
    pairing, rem = divmod(dot(r, s), 4)
    assert not rem
    return tuple(u-pairing*v for u, v in zip(r, s))


def verify_period():
    roots = {r: (v, b) for r, v, b in octad_roots()}
    checked = 0
    for s, (t, l) in constants().items():
        for r, (v, b) in roots.items():
            x, y, a, h = period(v, b)
            # Apply a coordinate swap or shift the chosen quartet by its value.
            if 0 in s:
                i, j = s.index(2), s.index(-2)
                d = v[i]-v[j]
            else:
                d = sum(u for u, i in zip(v, s) if i == 1)
            target = x, y, (a+d*t) % 2, (h+d*l) % 2
            assert period(*roots[reflected(r, s)]) == target
            checked += 1
    return checked


if __name__ == "__main__":
    print(Counter(constants().values()))
    print(verify_period())
