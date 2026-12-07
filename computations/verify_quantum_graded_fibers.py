#!/usr/bin/env python3
"""Exact checks for the full graded fibres over nonzero quantum parameters.

The finite root-of-unity grid checks all stabilizer types.  The cocycle,
indexed relation and cycle checks use formal Laurent monomials over
Q(zeta_12), not floating point.  Geometric exhaustiveness is proved in
sections/quantum_indexed.tex and is not inferred from this finite grid.
"""
from collections import Counter
from itertools import combinations, permutations, product
from math import gcd

N = 12
VARIABLES = 9
PERMS = tuple(permutations(range(4)))
ID = tuple(range(4))
PAIRS = tuple(combinations(range(4), 2))
TRIPLES = tuple(combinations(range(4), 3))
ONE = (0, (0,) * VARIABLES)


def unit(phase=0, variable=None):
    powers = [0] * VARIABLES
    if variable is not None:
        powers[variable] = 1
    return phase % N, tuple(powers)


def mul(a, b):
    return ((a[0] + b[0]) % N,
            tuple(x + y for x, y in zip(a[1], b[1])))


def power(a, n):
    return (a[0] * n % N, tuple(x * n for x in a[1]))


def div(a, b):
    return mul(a, power(b, -1))


def scalar_product(values):
    answer = ONE
    for value in values:
        answer = mul(answer, value)
    return answer


def compose(sigma, tau):
    return tuple(sigma[tau[a]] for a in range(4))


def inverse(sigma):
    return tuple(sigma.index(a) for a in range(4))


def sign(sigma):
    return (-1) ** sum(sigma[a] > sigma[b] for a, b in PAIRS)


def permute(sigma, t):
    inv = inverse(sigma)
    return tuple(t[inv[a]] for a in range(4))


def vproduct(t, u):
    return tuple(mul(a, b) for a, b in zip(t, u))


def vquotient(t, u):
    return tuple(div(a, b) for a, b in zip(t, u))


def projective(t):
    return tuple(div(value, t[0]) for value in t)


def cycles(sigma):
    answer = []
    unseen = set(range(4))
    while unseen:
        first = min(unseen)
        orbit = []
        a = first
        while a in unseen:
            orbit.append(a)
            unseen.remove(a)
            a = sigma[a]
        answer.append(tuple(orbit))
    return tuple(answer)


def cycle_product(t, cycle):
    return scalar_product(t[a] for a in cycle)


def cycle_invariants(sigma, t):
    cs = cycles(sigma)
    fixed = sorted(c[0] for c in cs if len(c) == 1)
    nontrivial = [c for c in cs if len(c) > 1]
    lengths = sorted(map(len, cs))
    if lengths == [1, 1, 1, 1]:
        return tuple(div(t[a], t[0]) for a in (1, 2, 3))
    if lengths == [1, 1, 2]:
        a, b = fixed
        return (div(t[b], t[a]),
                div(cycle_product(t, nontrivial[0]), power(t[a], 2)))
    if lengths == [2, 2]:
        return (div(cycle_product(t, cs[0]), cycle_product(t, cs[1])),)
    if lengths == [1, 3]:
        return (div(cycle_product(t, nontrivial[0]), power(t[fixed[0]], 3)),)
    assert lengths == [4]
    return ()


def q_from_face_phases(w):
    """Star normalization: q12=w3^-1, q13=w2, q23=w1^-1."""
    q = [[ONE for _ in range(4)] for _ in range(4)]
    for (a, b), exponent in [((1, 2), -w[3]),
                             ((1, 3), w[2]), ((2, 3), -w[1])]:
        q[a][b] = unit(exponent)
        q[b][a] = unit(-exponent)
    return q


def triangle(q, a, b, c):
    return scalar_product([q[a][b], q[b][c], q[c][a]])


def face_phases(q):
    assert all(value[1] == ONE[1] for row in q for value in row)
    return (triangle(q, 1, 2, 3)[0],
            -triangle(q, 0, 2, 3)[0] % N,
            triangle(q, 0, 1, 3)[0],
            -triangle(q, 0, 1, 2)[0] % N)


def gamma_from_triangles(q):
    return tuple(sigma for sigma in PERMS
                 if all(triangle(q, *triple) ==
                        triangle(q, *(sigma[a] for a in triple))
                        for triple in TRIPLES))


def predicted_group(w):
    counts = Counter(w)
    shape = tuple(sorted(counts.values(), reverse=True))
    n = w.count(0)
    if n == 1:
        return 3 if shape == (3, 1) else 1
    assert n == 0
    if shape == (4,):
        return 24 if w[0] == N // 2 else 12
    if shape == (3, 1):
        return 3
    if shape == (2, 2):
        a, b = counts
        return 4 if (a + b) % N == 0 else 2
    if shape == (2, 1, 1):
        repeated = next(a for a, multiplicity in counts.items()
                        if multiplicity == 2)
        return 2 if repeated == N // 2 else 1
    assert shape == (1, 1, 1, 1)
    return 1


def verify_stabilizer_table():
    fixtures = {}
    checked = 0
    for a, b, c in product(range(N), repeat=3):
        w = (a, b, c, (-a - b - c) % N)
        n = w.count(0)
        if n not in (0, 1):
            continue
        q = q_from_face_phases(w)
        assert face_phases(q) == w
        gamma = gamma_from_triangles(q)
        from_faces = tuple(sigma for sigma in PERMS
                           if all(w[sigma[i]] == sign(sigma) * w[i] % N
                                  for i in range(4)))
        assert gamma == from_faces
        assert len(gamma) == predicted_group(w)
        shapes = Counter(tuple(sorted(map(len, cycles(sigma))))
                         for sigma in gamma)
        if len(gamma) == 4:
            assert shapes == Counter({(1, 1, 1, 1): 1, (2, 2): 1, (4,): 2})
        if len(gamma) == 3:
            assert shapes == Counter({(1, 1, 1, 1): 1, (1, 3): 2})
        if len(gamma) == 12:
            assert all(sign(sigma) == 1 for sigma in gamma)
        key = n, tuple(sorted(Counter(w).values(), reverse=True)), len(gamma)
        fixtures.setdefault(key, (q, gamma))
        checked += 1
    assert len(fixtures) == 11
    print(f"PASS oriented-face rule and complete Gamma table: "
          f"{checked} exact zeta_12 face tuples, {len(fixtures)} strata.")
    return tuple(fixtures.values())


def cvector(q, sigma):
    inv = inverse(sigma)
    return tuple(div(q[inv[b]][inv[0]], q[b][0]) for b in range(4))


def hproduct(left, right):
    t, sigma = left
    u, tau = right
    return vproduct(t, permute(sigma, u)), compose(sigma, tau)


def hinverse(value):
    t, sigma = value
    inv = inverse(sigma)
    return tuple(power(x, -1) for x in permute(inv, t)), inv


def phi(q, value):
    t, sigma = value
    return vproduct(t, cvector(q, sigma)), sigma


def same_h(left, right):
    return left[1] == right[1] and projective(left[0]) == projective(right[0])


def verify_monomial_formulas(fixtures):
    t = tuple(unit(variable=a) for a in range(4))
    u = tuple(unit(variable=a + 4) for a in range(4))
    cases = 0
    negative = 0
    for q, gamma in fixtures:
        for sigma in gamma:
            c_sigma = cvector(q, sigma)
            assert projective(c_sigma) == projective(tuple(q[sigma[0]][b]
                                                          for b in range(4)))
            for i in (-3, 0, 1, 4):
                coefficient = lambda j, a: mul(t[sigma[a]],
                                               power(c_sigma[sigma[a]], j))
                for a, b in PAIRS:
                    ratio = div(mul(coefficient(i, a), coefficient(i + 1, b)),
                                mul(coefficient(i, b), coefficient(i + 1, a)))
                    assert mul(q[a][b], ratio) == q[sigma[a]][sigma[b]]
            for tau in gamma:
                composite = compose(sigma, tau)
                assert projective(cvector(q, composite)) == projective(
                    vproduct(c_sigma, permute(sigma, cvector(q, tau))))
                root = t, sigma
                change = u, tau
                direct = hproduct(hproduct(phi(q, change), root), hinverse(change))
                sigma_prime = compose(compose(tau, sigma), inverse(tau))
                base = vproduct(cvector(q, tau), permute(tau, t))
                expected = (vproduct(base, vquotient(u, permute(sigma_prime, u))),
                            sigma_prime)
                assert same_h(direct, expected)
                assert cycle_invariants(sigma_prime, direct[0]) == cycle_invariants(
                    sigma_prime, base)
                cases += 1
            if len(cycles(sigma)) > 1:
                changed = list(t)
                changed[min(cycles(sigma)[0])] = mul(
                    changed[min(cycles(sigma)[0])], unit(variable=8))
                # A new independent variable in one cycle cannot be removed
                # by any of the finitely many allowed permutation changes.
                for tau in gamma:
                    if compose(compose(tau, sigma), inverse(tau)) == sigma:
                        candidate = vproduct(cvector(q, tau), permute(tau, t))
                        assert cycle_invariants(sigma, tuple(changed)) != (
                            cycle_invariants(sigma, candidate))
                negative += 1
    print(f"PASS all-integer relations, shift cocycle, twisted action and cycle "
          f"criterion: {cases} formal Laurent cases, {negative} negative controls.")


def verify_fixed_torus_components():
    for sigma in PERMS:
        cs = cycles(sigma)
        lengths = tuple(map(len, cs))
        d = gcd(*lengths)
        allowed = [a for a in range(N)
                   if all(a * length % N == 0 for length in lengths)]
        assert len(allowed) == d
        for exponent in allowed:
            t = [None] * 4
            for cycle in cs:
                for j, a in enumerate(cycle):
                    t[a] = unit(-exponent * j)
            assert all(value is not None for value in t)
            assert projective(permute(sigma, tuple(t))) == projective(tuple(t))
        if lengths == (4,):
            assert d == 4
        if sorted(lengths) == [2, 2]:
            assert d == 2
    print("PASS fixed projective torus components: all 24 permutations, "
          "including mu_4 and the two (2,2) components.")


def verify_tetrahedral_example():
    q = q_from_face_phases((3, 3, 3, 3))
    gamma = gamma_from_triangles(q)
    assert len(gamma) == 12
    sigma = (1, 0, 3, 2)
    tau = (2, 3, 0, 1)
    t = tuple(unit(variable=a) for a in range(4))
    z, = cycle_invariants(sigma, t)
    transformed, = cycle_invariants(
        sigma, vproduct(cvector(q, tau), permute(tau, t)))
    assert transformed == mul(unit(6), power(z, -1))
    fixed_components = [p for p in gamma
                        if projective(cvector(q, p)) == (ONE,) * 4]
    assert len(fixed_components) == 3
    assert all(p[0] == 0 for p in fixed_components)
    three_cycle = (0, 2, 3, 1)
    for p in gamma:
        if compose(p, three_cycle) == compose(three_cycle, p):
            assert cycle_invariants(
                three_cycle, vproduct(cvector(q, p), permute(p, t))) == (
                    cycle_invariants(three_cycle, t))
    print("PASS A4 exceptional fibre: z -> -1/z, two three-cycle tori, "
          "ordinary-twist components restricted to C3.")


def verify_two_plane_matrix_formulas():
    import sympy as sp
    c00, c01, c10, c11, d00, d01, d10, d11 = sp.symbols('c00 c01 c10 c11 d00 d01 d10 d11')
    a, b, r, s, kappa = sp.symbols('a b r s kappa', nonzero=True)
    C = sp.Matrix([[c00, c01], [c10, c11]])
    D = sp.Matrix([[d00, d01], [d10, d11]])
    swap2 = sp.Matrix([[0, 1], [1, 0]])
    S = sp.diag(sp.eye(2), swap2)

    def block(M, first=1, second=1):
        return sp.diag(M, first, second)

    def zero(matrix):
        assert all(sp.cancel(entry) == 0 for entry in matrix), matrix

    even = block(C, 1, r)
    odd = even * S
    normal = block(D, 1, s)
    conjugate = D * C * D.inv()
    zero(normal * even * normal.inv() - block(conjugate, 1, r))
    zero(S * even * S / r - block(C / r, 1, 1 / r))
    zero(s * normal * odd * normal.inv() - block(s * conjugate, 1, s**2 * r) * S)
    zero(S * odd * S / r - block(C / r, 1, 1 / r) * S)

    # The centralizer equation g h = kappa h g: its outer block supplies
    # every scalar/sign condition listed in the theorem.
    g_even = block(D, a, b)
    g_odd = g_even * S
    upper = D * C - kappa * C * D
    zero(g_even * even - kappa * even * g_even
         - sp.diag(upper, a * (1 - kappa), b * r * (1 - kappa)))
    zero(g_odd * even - kappa * even * g_odd
         - sp.diag(upper, sp.Matrix([[0, a * (r - kappa)],
                                    [b * (1 - kappa * r), 0]])))
    odd_normalized = block(C) * S
    zero(g_even * odd_normalized - kappa * odd_normalized * g_even
         - sp.diag(upper, sp.Matrix([[0, a - kappa * b],
                                    [b - kappa * a, 0]])))
    zero(g_odd * odd_normalized - kappa * odd_normalized * g_odd
         - sp.diag(upper, a - kappa * b, b - kappa * a))

    # The trace-zero odd automorphism group has a nontrivial commutator
    # between these natural lifts of its component generators.
    E = sp.diag(swap2, 1, -1)
    zero(E * E - sp.eye(4))
    zero(S * S - sp.eye(4))
    zero(E * S * E.inv() * S.inv() - sp.diag(sp.eye(2), -1, -1))
    print('Two-plane GL2 rational-function identities: 4 conjugation laws, 4 centralizer blocks, component commutator PASS.')


def main():
    fixtures = verify_stabilizer_table()
    verify_monomial_formulas(fixtures)
    verify_fixed_torus_components()
    verify_tetrahedral_example()
    verify_two_plane_matrix_formulas()
    print("PASS exact algebraic certificates; full geometric necessity is "
          "a separate manuscript proof, not a finite-sample inference.")


if __name__ == "__main__":
    main()
