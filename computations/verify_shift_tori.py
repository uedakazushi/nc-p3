"""Necessary support tests for order dividing four, over Z and Z/4."""
from itertools import combinations, product
from math import gcd
from flint import fmpz_mat
from verify_terminal_spectra import order, reference

ONE = (1,)*4
ROWS = [w for w in product(range(5), repeat=4) if sum(w) == 4]
FOUR = list(product(range(4), repeat=4))
REF = {tuple(x//4 for x in a) for a in reference() if order(a) <= 4}
ADJ = {tuple(sorted([j]*s+[(j+1) % 4]*(4-s)))
       for s in range(1, 4) for j in range(4)}
LOW = {1: {"0000"}, 2: {"0002", "0022"}, 4: {"0012", "0023", "0123", "1133"}}


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def directions(r):
    spaces = set()
    for c in combinations(ROWS, 3-r):
        if fmpz_mat([ONE, *c]).rank() != 4-r:
            continue
        if r == 3:
            spaces.add(ONE)
        if r == 2:
            spaces.add(tuple(sorted(c[0])))
        if r == 1:
            v = [(-1)**j*int(fmpz_mat([s[:j]+s[j+1:] for s in (ONE, *c)]).det())
                 for j in range(4)]
            v = tuple(sorted(i//gcd(*v) for i in v))
            spaces.add(min(v, tuple(-i for i in reversed(v))))
    return spaces


def allowed(r, v):
    if r == 3:
        return [ONE], {x for x in FOUR if sum(x) % 4 == 0}
    if r == 2:
        rows = [w for w in ROWS if fmpz_mat([ONE, v, w]).rank() == 2]
        g = gcd(*(z-v[0] for z in v))
        q = tuple((u-v[0])//g for u in v)
        return rows, {x for x in FOUR if sum(x) % 4 == 0 and dot(x, q) % 4 == 0}
    return ([w for w in ROWS if dot(w, v) == 0],
            {tuple(t*i % 4 for i in v) for t in range(4)})


def patterns(r):
    found = set()
    for v in directions(r):
        rows, group = allowed(r, v)
        assert len(group) == 4**r
        for x in FOUR:
            cos = {tuple((a+b) % 4 for a, b in zip(x, z)) for z in group}
            if x != min(cos):
                continue
            support = [w for w in rows if not dot(x, w) % 4
                       and (4 not in w or x[w.index(4)] == 2)]
            support = [w for w in support if 4 not in w
                       or any(2 <= p[w.index(4)] < 4 for p in support)]
            if (not support or not all(map(any, zip(*support)))
                    or fmpz_mat(support).rank() < 4-r):
                continue
            spectra = {tuple(sorted(s)) for s in cos}
            if spectra & ADJ:
                continue
            b = min(n for n in (1, 2, 4) if tuple(i*n % 4 for i in x) in group)
            labels = tuple(''.join(map(str, t)) for t in sorted(spectra & REF))
            assert LOW[b].intersection(labels)
            if sum(x) % 2:
                assert r == 1 and len(labels) == 4
            found.add((b, labels))
    return sorted(found)


if __name__ == '__main__':
    assert len(REF) == 19 and len(ADJ) == 12
    for r, count in [(3, 1), (2, 4), (1, 15)]:
        options = patterns(r)
        assert len(options) == count
        for b, labels in options:
            print(r, b, ' '.join(labels))
    print('PASS: seven reference spectra suffice for positive rank')
