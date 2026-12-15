"""Exact local corrections and normal sectors of the Walsh quantum window."""
from itertools import product
from sympy import I, Rational, simplify, Integer
from verify_quantum_component_intersection import commutators, triangles, K, center


def weights():
    values = set()
    for m, root in [(2, Integer(-1)), (4, I)]:
        for j in range(m):
            correction = simplify(sum((root**(a*j)-1)/((1-root**a)*(1-root**(-a)))
                                      for a in range(1, m))/m)
            assert correction == -Rational(j*(m-j), 2*m)
            values.add(-2*correction)
    assert values == {0, Rational(1, 2), Rational(3, 4), 1}
    # Degrees <= 3. At degree 3 dualize to degree 1.
    sums = {0}
    for _ in range(19):
        sums = {x+y for x in sums for y in values}
    result = {}
    for n, upper in [(1, 1), (2, 2), (3, 2)]:
        candidates = []
        for w in sorted(sums):
            h = 2+Rational(n*n, 8)-w/2
            if h.is_Integer and 0 <= h <= upper and (n != 3 or w in result[1]):
                candidates.append((w, int(h)))
        result[n] = dict(candidates)
    assert result[1] == {Rational(9, 4): 1, Rational(17, 4): 0}
    assert result[2] == {1: 2, 3: 1, 5: 0}
    assert result[3] == {Rational(9, 4): 2, Rational(17, 4): 1}
    for n, expected in [(3, {1, 2}), (4, {2, 5}), (6, {4, 6, 8})]:
        lower = {0: 1, 4: 0} if n == 4 else result[n-4] if n == 6 else {w: 0 for w in result[3]}
        assert {h+2+Rational(n*n, 8)-Rational(w, 2)
                for w, h in lower.items()} == expected
    return result


def quantum():
    # Arbitrary indexed permutation and diagonal twist affect neither group.
    from itertools import permutations
    base = commutators((1, 3, 1))
    orbit = {triangles(base, p) for p in permutations(K)}
    assert len(orbit) == 2
    for t in orbit:
        q = commutators(t)
        def ratios(e):
            power = [sum(q[a][b]*e[b] for b in K) for a in K]
            return tuple((x-power[0]) % 4 for x in power[1:])
        group = {ratios((-sum(v),)+v) for v in product(K, repeat=3)}
        assert len(group) == 16
        assert len({tuple(2*x % 4 for x in g) for g in group}) == 4
        assert all(not any(sum(b[i]*g[i-1] for i in range(1,4)) % 4
                           for g in group) for b in center(t))
        # The four letters give distinct classes. Count their monomial
        # products grouped by the induced shift, for an independent check.
        for n, expected in [(1, [1]*4), (2, [1]*10), (3, [1]*12+[2]*4),
                            (4, [2]*15+[5]), (6, [4]*6+[6]*10)]:
            from collections import Counter
            counts = Counter(ratios(e) for e in product(range(n+1), repeat=4)
                             if sum(e) == n)
            assert sorted(counts.values()) == expected
    return sorted(orbit)


def counts_over_center():
    """Normalize projective phases by r0=0. Conjugate by all even permutations."""
    from itertools import permutations
    from collections import Counter
    expected = {
        (0, 1, 2, 3): [16]*4,
        (0, 0, 1, 2): [16]*4,
        (0, 0, 1, 1): [8, 10, 8, 10],
        (0, 0, 0, 1): [6]*4,
        (0, 0, 0, 0): [2, 3, 2, 3],
    }
    for theta in ((1, 3, 1), (3, 1, 3)):
        q = commutators(theta)
        group = [p for p in permutations(K) if triangles(q, p) == theta]
        for pattern, sizes in expected.items():
            stabilizer = [p for p in group if tuple(pattern[i] for i in p) == pattern]
            counts = []
            for degree in K:
                phases = {(0,)+x for x in product(K, repeat=3) if sum(x) % 4 == degree}
                assert len(phases) == 16
                orbits = set()
                for x in phases:
                    orbit = set()
                    for p in stabilizer:
                        y = tuple((x[p.index(i)]+q[p[0]][i]) % 4 for i in K)
                        orbit.add(tuple((z-y[0]) % 4 for z in y))
                    assert x in orbit <= phases
                    orbits.add(frozenset(orbit))
                assert sum(map(len, orbits)) == len(phases)
                counts.append(len(orbits))
                if len(stabilizer) == 12 and degree == 0:
                    assert sorted(map(len, orbits)) == [4, 12]
            assert counts == sizes
        kernel = [(0,)+x for x in product(K, repeat=3) if sum(x) % 4 == 0]
        assert Counter((a+b-c-d) % 4 for a,b,c,d in kernel) == {0: 8, 2: 8}
        assert {(3*a-b-c-d) % 4 for a,b,c,d in kernel} == {0}
    return list(expected.values())


if __name__ == "__main__":
    print("PASS", weights(), quantum(), counts_over_center())
