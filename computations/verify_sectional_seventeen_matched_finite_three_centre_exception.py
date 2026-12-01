"""Finite three-centre M=1 census and common-line intersection tests."""
from collections import Counter
from itertools import combinations, product


def tails(t, v, floor=(0, 0)):
    if t == v == 0:
        yield ()
        return
    for i in range(t+1):
        for k in range(v+1):
            if (i, k) != (0, 0) and (i, k) >= floor:
                for rest in tails(t-i, v-k, (i, k)):
                    yield ((i, k),) + rest


def profiles():
    for t0 in range(4):
        for v0 in range(1, 4):
            for rest in tails(3-t0, 3-v0):
                parts = ((t0, v0),) + rest
                common = sum(min(t, v) for t, v in parts)
                if common > 2 or common == 2 and v0 > t0:
                    continue
                for x in ([2] if t0 == 0 else [3, 4] if t0 == 1 else [3]):
                    yield x, parts


def labels():
    for degree, positive in [(2, 3), (3, 7)]:
        for places in combinations(range(8), positive):
            yield degree, tuple(int(i in places) for i in range(8))


def geometrical_degrees(parts, x, label):
    degree, mult = label
    idx = 0
    line = degree
    terminal = 0
    for b, (t, v) in enumerate(parts):
        eps = v-int(b == 0)
        length = 2*t+eps
        passes = eps+(x-2)*int(b == 0)
        z = 0
        for k in range(length):
            line -= int(k < passes) * mult[idx]
            z += int(k < passes) - int(t <= k < t+eps)
            assert z >= 0
            last = k+1 == length
            diff = mult[idx] - (0 if last else mult[idx+1])
            if diff < 0 or (z > 0 and not last and diff != 0):
                return None
            if last and z:
                assert b == 0 and x == 3 and z == 1
                terminal = diff
            idx += 1
    assert idx == 8
    return line, terminal


def census():
    counts = Counter()
    surviving_profiles = []
    type_counts = Counter()
    for x, parts in profiles():
        if x > 3:
            continue
        first = (1, 0) if x == 2 else (0, 1)
        second = (1, 0)
        choices = [(label, geometrical_degrees(parts, x, label)) for label in labels()]
        candidates = set()
        for (p, pg), (q, qg) in product(choices, repeat=2):
            if (pg, qg) != (first, second):
                continue
            if p[0]*q[0] - sum(a*b for a, b in zip(p[1],q[1])) != 4:
                continue
            pair = tuple(sorted((p[0], q[0]))) if x == 2 else (p[0], q[0])
            candidates.add(pair)
        counts[x, tuple(sorted(candidates))] += 1
        if candidates:
            surviving_profiles.append((x, parts, sorted(candidates)))
            type_counts.update((x, p) for p in candidates)
    return counts, surviving_profiles, type_counts




def whole_chain_lines(parts):
    lengths = [2*t+v-int(b == 0) for b,(t,v) in enumerate(parts)]
    # For x=3, L passes v_b positions at every support.
    for use in product((0,1), repeat=len(parts)):
        flags = [n*u for n,u in zip(lengths,use)]
        if sum(flags) != 4:
            continue
        if sum(v*u for (t,v),u in zip(parts,use)) > 1:
            continue
        # The old class has plane degree 3 and is nef.
        if sum((t+v-int(b == 0))*u for b,((t,v),u) in enumerate(zip(parts,use))) > 3:
            continue
        yield tuple(u for n,u in zip(lengths,use) for _ in range(n))


def representatives(parts):
    relevant = [(p, geometrical_degrees(parts,3,p)) for p in labels()]
    for (p,pg),(q,qg) in product(relevant, repeat=2):
        if (pg,qg) != ((0,1),(1,0)):
            continue
        if p[0]*q[0]-sum(a*b for a,b in zip(p[1],q[1])) == 4:
            yield p,q


def line_degree(label, m):
    return label[0]-sum(a*b for a,b in zip(label[1],m))


marked = [p for x,p,_ in census()[1] if x == 3 and
          sum(t>0 and v==0 for t,v in p[1:]) == 1]
assert len(marked) == 6
only = ((1,1),(0,1),(1,0),(1,1))
for parts in marked:
    extra_line = any(line_degree(p,m)==line_degree(q,m)==0 for m in whole_chain_lines(parts)
                     for p,q in representatives(parts))
    extra_mixed = any(t*v for t,v in parts[1:])
    assert (extra_line or extra_mixed) == (parts == only)
    print(parts, "additional mixed predecessor", extra_mixed, "possible line", extra_line)

# At the remaining profile every predecessor chain has image outside the two axes.
cuts = (0,3,5,6)
possible = [(p,q) for p,q in representatives(only)
            if all(w[1][i] == w[1][i+1] for w in (p,q) for i in cuts)]
assert possible == [((2,(1,1,1,0,0,0,0,0)), (2,(0,0,0,0,0,1,1,1)))]
print("Only pencil multiplicities:", possible[0])

p,q=possible[0]
assert p[0]+q[0]-4 == 0
assert tuple(1-a-b for a,b in zip(p[1],q[1])) == (0,0,0,1,1,0,0,0)
print("The residual axis-plane divisor contains the required exterior predecessor.")
