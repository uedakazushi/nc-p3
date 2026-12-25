"""Even signed monodromy of octads and the three sets of eight roots."""

from collections import Counter
from functools import reduce
from itertools import combinations_with_replacement

from reflection_pencil_groups import generated, multiply
from reflection_triality import (
    IDENTITY, SIGNED, index, line_action, on_short_roots, order, triple,
)

EVEN = frozenset(p for p in SIGNED if p[8] < 16)
ROWS = {
    'P': (2, '222', '111'), 'I': (2, '444', '000'),
    'U': (2, '444', '111'), 'Q': (3, '444', '222'),
    'V': (4, '666', '222'), 'W': (6, '666', '222'),
}
for frame in 'vjk':
    for symbol, d8, d4 in [('L', '24', '02'), ('F', '46', '13')]:
        ROWS[symbol+frame] = (int(d8[0]), *(
            ''.join(d[int(frame != i)] for i in 'vjk') for d in (d8, d4)))

CASES = (
    ((2, 1, 4, 3), (2, 1, -3, -4), (1, 3, 4, 2), (1, 4, -3, -2)),
    ((1, 3, -2, -4), (2, 3, 4, 1), (4, -2, 1, -3)),
)


def permutation(row):
    """Signed images are numbered from one, as in the manuscript."""
    if sorted(map(abs, row)) != [1, 2, 3, 4]:
        raise ValueError(row)

    def transform(x):
        result = [0]*4
        for i, e in enumerate(row):
            result[abs(e)-1] = x[i] if e > 0 else -x[i]
        return result

    return on_short_roots(transform)


def restrict(p, i):
    width = len(p)//3
    return bytes(x-i*width for x in p[i*width:(i+1)*width])


def row(p):
    def indices(q):
        return ''.join(str(index(restrict(q, i))) for i in range(3))
    key = (order(p), indices(p), indices(line_action(p)))
    return next(label for label, data in ROWS.items() if data == key)


TYPES = {p: row(p) for p in EVEN if p != IDENTITY}


def example(case):
    branch = tuple(map(permutation, case))
    assert reduce(multiply, branch) == IDENTITY and generated(branch) == EVEN
    labels = tuple(TYPES[p] for p in branch)
    out = []
    for i in range(2):
        # The base changes ramify at (b,c) and (a,c) respectively.
        ramified = [name in ('U', 'W') or name.endswith('jv'[i])
                    for name in labels]
        assert sum(ramified) == 2
        changes = tuple(multiply(p, p) if r else p for p, r in zip(branch, ramified))
        defects = tuple(sum(index(restrict(q, i))*(1 if r else 2)
                            for q, r in zip(perms, ramified))
                        for perms in (changes, tuple(map(line_action, changes))))
        # Append the sheet of the base double cover to each permutation.
        marked = tuple(p+(bytes((25, 24)) if r else bytes((24, 25)))
                       for p, r in zip(branch, ramified))
        subgroup = {p[:24] for p in generated(marked) if p[24] == 24}
        out.append((len(subgroup), defects, tuple(q == IDENTITY for q in changes)))
    return labels, out


def special_values():
    """Extra positive cycles besides a,b,c, with the S3 obstruction."""
    nontrivial = {name for p, name in TYPES.items() if index(triple(line_action(p)))}
    options = ('P', 'Q', 'Lj', 'Lk', 'Fj', 'Fk')
    for a in ('Lv', 'Fv'):
        for b in ('Lj', 'Fj'):
            for c in ('U', 'W'):
                for n in range(4):
                    for extra in combinations_with_replacement(options, n):
                        seq = (a, b, c)+extra
                        if sum(int(ROWS[s][-1][0]) for s in seq) != 6:
                            continue
                        if sum(s in nontrivial for s in seq) >= 3:
                            yield seq


if __name__ == '__main__':
    print(len(EVEN), sorted(Counter(TYPES.values()).items()))
    for case in CASES:
        print(*example(case))
    print(list(special_values()))
