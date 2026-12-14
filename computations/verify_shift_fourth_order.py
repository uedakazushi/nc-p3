"""All primitive fourth-power spectra of order eight. Integer support tests only."""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd


def counts(word):
    return tuple(word.count(i) for i in range(3))


def difference(x, y):
    return tuple(i-j for i, j in zip(x, y))


def spans(rows):
    for (a,b,c), (d,e,f), (g,h,i) in combinations(rows, 3):
        if a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g):
            return True
    return False


def spectra():
    pairs = list(combinations_with_replacement(range(4), 2))
    found = set()
    for weights in combinations_with_replacement(range(8), 4):
        if weights[0] or gcd(*weights, 8) != 1:
            continue
        def value(pair):
            return sum(weights[i] for i in pair) % 8
        if spans([difference(counts(p), counts(q)) for p, q in combinations(pairs, 2)
                  if value(p) == value(q)]):
            found.add(min(tuple(sorted((a*x+b) % 8 for x in weights))
                          for a in (1, 3, 5, 7) for b in range(8)))
    return found


@lru_cache(None)
def independent(content):
    return spans([difference(x, content[0]) for x in content[1:]])


def test(weights, c):
    def value(word):
        return sum(weights[i] for i in word) % 8

    cycles = []
    for q in product(range(4), repeat=4):
        if value(q) != c:
            continue
        cycle = {q[i:]+q[:i] for i in range(4)}
        if q == min(cycle):
            cycles.append(cycle)
    found = []
    pairs = [[i for i in range(16) if value(divmod(i, 4)) == z] for z in range(8)]
    for mask in range(1, 1 << len(cycles)):
        selected = [v for j, v in enumerate(cycles) if mask >> j & 1]
        rows = [0]*16
        for v in selected:
            for i, j, k, l in v:
                rows[4*i+j] |= 1 << (4*k+l)
        if any(r.bit_count() == 1 for r in rows):
            continue
        if any(not (rows[5*i] or rows[4*i+j] or rows[4*j+i])
               for i, j in product(range(4), repeat=2) if i != j):
            continue
        if not independent(tuple(sorted({counts(min(v)) for v in selected}))):
            continue
        choices = []
        for z, block in enumerate(pairs):
            present = [rows[i] for i in block if rows[i]]
            if not present:
                choices.append([0])
                continue
            low = 1 if len(set(present)) == 1 else 2
            choices.append([r for r in range(low, len(present))
                            if (2*z-c) % 8 or r % 2 == 0])
        for ranks in product(*choices):
            if sum(ranks) == 6 and all(r == ranks[(c-z) % 8] for z, r in enumerate(ranks)):
                found.append((c, ranks, sorted(min(v) for v in selected)))
    print(c, len(cycles), (1 << len(cycles))-1, len(found))
    return found


if __name__ == '__main__':
    assert spectra() == {(0, 1, 2, 4)}
    survivors = [x for c in range(8) for x in test((0, 1, 2, 4), c)]
    expected = '0013 0031 0103 0122 0212 0221 1112 1333'.split()
    assert survivors == [(5, (1,1,1,1,1,1,0,0), [tuple(map(int, q)) for q in expected])]
    print('PASS: one candidate before the exchange-ratio contradiction.')
