"""Signed triples in W(D6): two Hurwitz tests for a quartic pencil.

The first test uses representatives modulo conjugacy by all signed
permutations. The second counts every element preserving three fixed pairs.
"""
from itertools import combinations, permutations, product

LETTERS = (1, 2, 3, 4, 5, 6)
TRIPLES = tuple(combinations(LETTERS, 3))
TRANSVERSALS = tuple(t for t in TRIPLES if len({i % 3 for i in t}) == 3)


def partitions(n, minimum=1):
    if n == 0:
        yield ()
    for i in range(minimum, n+1):
        for p in partitions(n-i, i):
            yield (i,)+p


def signed_types():
    for lengths in partitions(6):
        for signs in product([1, -1], repeat=len(lengths)):
            if signs.count(-1) % 2:
                continue
            parts = tuple(i*s for i, s in zip(lengths, signs, strict=True))
            if parts == tuple(sorted(parts, key=lambda x: (abs(x), -x))):
                yield parts


def representative(parts):
    letters = []
    for n in parts:
        i = len(letters)+1
        letters += list(range(i+1, i+abs(n)))+[i if n > 0 else -i]
    return tuple(letters)


def paired_group():
    for p in permutations(range(3)):
        for t in product([0, 1], repeat=3):
            perm = tuple(p[i % 3]+1+3*((i//3) ^ t[i % 3]) for i in range(6))
            for signs in product([1, -1], repeat=6):
                if signs.count(-1) % 2 == 0:
                    yield tuple(i*s for i, s in zip(perm, signs, strict=True))


def move(g, i):
    return g[i-1] if i > 0 else -g[-i-1]


def powers(g):
    h = LETTERS
    while True:
        yield h
        h = tuple(move(g, i) for i in h)
        if h == LETTERS:
            break


def defects(g, triples):
    """Return order, parity index and signed index minus four parity indices."""
    fixed_a = fixed_b = m = 0
    for h in powers(g):
        m += 1
        for t in triples:
            if any(abs(h[i-1]) not in t for i in t):
                continue
            if sum(h[i-1] < 0 for i in t) % 2:
                continue
            fixed_a += 2
            # Each cycle with positive sign product contributes two choices.
            seen = set()
            choices = 1
            for i in t:
                if i in seen:
                    continue
                j = i
                while abs(j) not in seen:
                    seen.add(abs(j))
                    j = move(h, j)
                choices *= 2 if j == i else 0
            fixed_b += choices
    if fixed_a % m or fixed_b % m:
        raise ArithmeticError("nonintegral cycle count")
    a = 2*len(triples)-fixed_a//m
    b = 8*len(triples)-fixed_b//m
    return m, a, b-4*a


def compatible_actions():
    all_cases = [defects(representative(p), TRIPLES) for p in signed_types()]
    pair_cases = [defects(g, TRANSVERSALS) for g in paired_group()]
    if min(z for _, _, z in all_cases+pair_cases) < 0:
        raise ArithmeticError("negative excess")
    return ((len(all_cases), sorted({x for x in all_cases if x[2] <= 8})),
            (len(pair_cases), sorted({x for x in pair_cases if x[2] <= 8})))


def octet_symmetries(p=101, i=10):
    """Symmetries of the eight branch values after reduction, i^2=-1."""
    if (i*i+1) % p:
        raise ValueError("expected a square root of -1")
    octet = tuple(x % p for t in [1, i, 2, 3] for x in [t, -t])
    if len(set(octet)) != 8:
        raise ValueError("bad reduction")

    def chart(a, b, c):
        # Projective chart sending a,b,c to zero, infinity, one.
        def value(x):
            if x == b:
                return None
            return ((x-a)*(c-b)*pow((x-b)*(c-a), -1, p)) % p

        return {value(x): x for x in octet}

    fixed = chart(*octet[:3])
    maps = []
    for triple in permutations(octet, 3):
        test = chart(*triple)
        if fixed.keys() == test.keys():
            perm = {v: test[k] for k, v in fixed.items()}
            maps.append(tuple(octet.index(perm[x]) for x in octet))
    return maps


if __name__ == "__main__":
    for size, cases in compatible_actions():
        print(size, cases)
    print("octet", octet_symmetries())
