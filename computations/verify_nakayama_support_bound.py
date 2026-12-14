"""Smith exponents and necessary Koszul characters. Exact integer arithmetic."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from flint import fmpz_mat


def primary_bases(rows, dimension):
    bounds = []
    for r in range(1, dimension+1):
        counts = Counter()
        for subset in combinations(rows, r):
            if not all(map(any, zip(*subset))):
                continue
            d = int(fmpz_mat(subset).snf()[r-1, r-1])
            if d:
                counts[d & -d] += 1
        print(dimension, r, sorted(counts.items()))
        bounds.append(max(counts))
    return bounds


def spectra(n, length):
    for x in combinations_with_replacement(range(n), length):
        if any(a % 2 for a in x) and all(
                x <= tuple(sorted(a*u % n for a in x)) for u in range(3, n, 2)):
            yield x


def weight(x, w, n):
    return sum(a*b for a, b in zip(x, w)) % n


def positive(n, x, relations):
    history = [[1]+[0]*(n-1)]
    steps = [x, relations, [-a for a in x], [0]]
    for degree in range(1, 25):
        result = [0]*n
        for j, chars in enumerate(steps[:degree], 1):
            for i, m in enumerate(history[-j]):
                for a in chars:
                    result[(i+a) % n] += m if j % 2 else -m
        if min(result) < 0:
            return False
        history.append(result)
    return True


def global_check():
    rows = [w for w in product(range(5), repeat=4) if sum(w) == 4]
    bounds = primary_bases(rows, 4)
    assert max(bounds[:3]) <= 8 and bounds[3] == 32
    for n in (16, 32):
        passed = set()
        for x in spectra(n, 4):
            allowed = [w for w in rows if weight(x, w, n) == 0
                       and (4 not in w or x[w.index(4)] == n//2)]
            if len(allowed) < 4 or fmpz_mat(allowed).rank() < 4:
                continue
            available = Counter((a+b) % n for a in x for b in x)
            for pairs in combinations_with_replacement(range(n//2+1), 3):
                r = tuple(b for a in pairs for b in (a, -a % n))
                if Counter(r)-available or not positive(n, x, r):
                    continue
                print(n, x, pairs)
                # Every cyclic adjacent pair is a term of some relation.
                words = [v for v in product(range(4), repeat=4)
                         if tuple(v.count(i) for i in range(4)) in allowed
                         and all((x[v[i-1]]+x[v[i]]) % n in r for i in range(4))]
                if words and fmpz_mat([[v.count(i) for i in range(4)]
                                       for v in words]).rank() == 4:
                    passed.add(x)
        assert passed == ({(1,1,5,9), (1,1,5,13), (1,1,9,13), (1,5,9,13)}
                          if n == 16 else {(1,5,21,29)})
    x = (1,5,21,29)
    assert {w for w in rows if weight(x,w,32)==0} == {
        (3,0,0,1),(1,1,0,2),(1,2,1,0),(1,0,3,0)}
    for j in (1,2,3):
        assert [(a,b) for a,b in product(range(4),repeat=2)
                if (x[a]+x[b]-1-x[j])%32==0] == [(0,j),(j,0)]
    # q3 = z^-1, q1*q3^2 = q1^2*q2 = q2^3 = z^-1.
    e3 = -1
    e1 = -1-2*e3
    e2 = -1-2*e1
    assert (3*e2+1) % 32 == 24


def central_check():
    rows = [w for w in product(range(4), repeat=3) if 1 <= sum(w) <= 3]
    bounds = primary_bases(rows, 3)
    assert max(bounds[:2]) <= 2 and bounds[2] == 8
    for n in (4, 8):
        passed = set()
        for x in spectra(n, 3):
            allowed = [w for w in rows if weight(x, w, n) == 0
                       and (3 not in w or x[w.index(3)] == 0)]
            cubics = [w for w in allowed if sum(w) == 3]
            if (cubics and all(map(any, zip(*cubics)))
                    and fmpz_mat(allowed).rank() == 3):
                passed.add(x)
                print(n, x, sorted(cubics))
        assert passed == ({(0,1,2), (1,1,2), (1,2,2), (1,2,3)}
                          if n == 4 else {(1,4,6)})


def eighth_check():
    """Merge equal eigenvalues before checking possible 8-torsion."""
    n = 8
    seen = set()
    ranks = set()
    for x in spectra(n, 4):
        available = Counter((a+b) % n for a in x for b in x)
        for pairs in combinations_with_replacement(range(n//2+1), 3):
            r = tuple(b for a in pairs for b in (a, -a % n))
            if Counter(r)-available or not positive(n, x, r):
                continue
            words = [v for v in product(range(4), repeat=4)
                     if sum(x[i] for i in v) % n == 0
                     and all((x[v[j-1]] + x[v[j]]) % n in r for j in range(4))
                     and (v[:2] != v[2:] or (x[v[0]] + x[v[1]]) % n == 0)
                     and (len(set(v)) > 1 or x[v[0]] == 4)]
            eig = sorted(set(x))
            rows = {tuple(sum(x[i] == t for i in v) for t in eig) for v in words}
            if not any((d := int(fmpz_mat(s).snf()[k-1,k-1])) and d % 8 == 0
                       for k in range(1,len(eig)+1) for s in combinations(rows,k)
                       if all(map(any,zip(*s)))):
                continue
            seen.add(x)
            if all(a%2 for a in x):
                ranks.add((x, tuple(r.count(k) for k in (0,2,4))))
            if any(a % 2 == 0 for a in x):
                i,j = [l for l,a in enumerate(x) if a % 2 == 0]
                assert all(v.count(i)==v.count(j) for v in words)
    odd = {(1,1,1,5),(1,1,3,5),(1,1,3,7),(1,1,5,5),(1,1,5,7),(1,3,5,7)}
    mixed = {(0,1,2,5),(0,1,5,6),(1,2,4,5),(1,4,5,6)}
    assert seen == odd | mixed
    print('Eighth supports:', sorted(seen))
    return ranks


if __name__ == '__main__':
    assert __debug__
    central_check()
    global_check()
    eighth_check()
