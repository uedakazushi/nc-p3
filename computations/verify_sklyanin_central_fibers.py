#!/usr/bin/env python3
"""Exact finite checks for the central Sklyanin graded-fiber calculation.

Run from the repository root:
    python computations/verify_sklyanin_central_fibers.py

The paper identifies the relevant group with the scalar extension of
H_3 semidirect C_m, for m = 1, 2, 4.  This script checks that finite model,
its faithful SL_3 realization over Q(zeta_3), and the polynomial identities
used in the representative formulas.  It does not prove the identification
with all indexed automorphisms, AS regularity, or exhaustiveness of the
geometric classification.  No floating-point or sampled-parameter tests
are used.  Dependencies: Python standard library and SymPy.

Conventions: X e_j = e_(j+1), Z e_j = zeta^j e_j, ZX = zeta XZ;
D_(a,b) = zeta^(ab/2) X^a Z^b, with 1/2 = 2 in F_3;
omega((a,b),(c,d)) = bc-ad.  Thus D_v D_w = zeta^(omega(v,w)/2)D_(v+w).
The normalized Fourier matrix P acts on v by A(v)=(-b,a).
"""

from collections import Counter
from itertools import combinations, product
import json
from math import gcd

import sympy as sp


VECTORS = tuple(product(range(3), repeat=2))


def omega(v, w):
    return (v[1] * w[0] - v[0] * w[1]) % 3


def add(v, w):
    return ((v[0] + w[0]) % 3, (v[1] + w[1]) % 3)


def action(v, j, m):
    """A^(4j/m) v over F_3, where A=[[0,-1],[1,0]]."""
    for _ in range((4 // m * j) % 4):
        v = (-v[1] % 3, v[0])
    return v


def lift_product(x, y, m):
    v, w = x[:2], action(y[:2], x[3], m)
    return (*add(v, w), (x[2] + y[2] + 2 * omega(v, w)) % 3,
            (x[3] + y[3]) % m)


def projective_product(x, y, m):
    return (*add(x[:2], action(y[:2], x[2], m)), (x[2] + y[2]) % m)


class GroupTable:
    """A fully checked finite multiplication table with conjugacy utilities."""

    def __init__(self, elements, multiply):
        self.elements = tuple(elements)
        self.index = {x: i for i, x in enumerate(self.elements)}
        self.order = len(self.elements)
        assert len(self.index) == self.order
        self.table = [[self.index[multiply(x, y)] for y in self.elements]
                      for x in self.elements]
        self.identity = 0
        assert self.elements[0] == (0,) * len(self.elements[0])
        indices = list(range(self.order))
        assert self.table[0] == indices
        assert [row[0] for row in self.table] == indices
        self.inverse = []
        for i in indices:
            candidates = [j for j in indices
                          if self.table[i][j] == 0 and self.table[j][i] == 0]
            assert len(candidates) == 1
            self.inverse.append(candidates[0])
        for i, j in product(indices, repeat=2):
            ij = self.table[i][j]
            for k in indices:
                assert self.table[ij][k] == self.table[i][self.table[j][k]]

        unseen, classes = set(indices), []
        while unseen:
            x = min(unseen)
            conjugates = frozenset(self.conjugate(g, x) for g in indices)
            assert conjugates <= unseen
            classes.append(conjugates)
            unseen -= conjugates
        self.classes = tuple(classes)
        self.class_of = {x: i for i, cl in enumerate(classes) for x in cl}
        assert len(self.class_of) == self.order

    def conjugate(self, g, x):
        return self.table[self.table[g][x]][self.inverse[g]]

    def centralizer(self, x):
        return {g for g in range(self.order)
                if self.table[g][x] == self.table[x][g]}

    def generated_by(self, generators):
        reached, frontier = {0}, [0]
        while frontier:
            x = frontier.pop()
            for g in generators:
                y = self.table[g][x]
                if y not in reached:
                    reached.add(y)
                    frontier.append(y)
        return reached


def verify_finite_group(m):
    lift = GroupTable(product(range(3), range(3), range(3), range(m)),
                      lambda x, y: lift_product(x, y, m))
    quotient = GroupTable(product(range(3), range(3), range(m)),
                          lambda x, y: projective_product(x, y, m))
    projection = [quotient.index[(x[0], x[1], x[3])] for x in lift.elements]
    for x, y in product(range(lift.order), repeat=2):
        assert projection[lift.table[x][y]] == quotient.table[projection[x]][projection[y]]
    center = [lift.index[(0, 0, c, 0)] for c in range(3)]
    assert {x for x in range(lift.order)
            if len(lift.centralizer(x)) == lift.order} == set(center)

    # Central multiplication acts on finite conjugacy classes.  Its orbits
    # must agree with conjugacy classes computed independently in V rtimes C_m.
    central_action = []
    for cl in lift.classes:
        shifted = frozenset(lift.table[center[1]][x] for x in cl)
        target = lift.class_of[min(shifted)]
        assert shifted == lift.classes[target]
        central_action.append(target)
    unseen, central_orbits = set(range(len(lift.classes))), []
    while unseen:
        i = min(unseen)
        orbit = {i, central_action[i], central_action[central_action[i]]}
        assert central_action[central_action[central_action[i]]] == i
        assert orbit <= unseen
        central_orbits.append(orbit)
        unseen -= orbit
    projected_classes = []
    for orbit in central_orbits:
        projected = frozenset(projection[x] for i in orbit for x in lift.classes[i])
        assert projected in quotient.classes
        projected_classes.append(projected)
    assert len(set(projected_classes)) == len(quotient.classes) == len(central_orbits)
    assert len(quotient.classes) == {1: 9, 2: 6, 4: 6}[m]
    assert len(lift.classes) == {1: 11, 2: 10, 4: 14}[m]

    branches, commutator_orders = Counter(), Counter()
    normalization_checks = 0
    for qclass in quotient.classes:
        q = min(qclass)
        a, b, j = quotient.elements[q]
        x = lift.index[(a, b, 0, j)]
        branch = "scalar" if (a, b, j) == (0, 0, 0) else (
            "translation" if j == 0 else "nonidentity_coset")
        branches[branch] += 1
        actual = lift.centralizer(x)
        expected_order = {"scalar": 27 * m, "translation": 9,
                          "nonidentity_coset": 3 * m}[branch]
        assert len(actual) == expected_order
        assert len(lift.classes[lift.class_of[x]]) * len(actual) == lift.order

        # Every projective centralizer element has three lifts.  Its scalar
        # commutator image gives exactly the residual identification of lambda.
        qcentralizer = quotient.centralizer(q)
        preimage = {g for g in range(lift.order) if projection[g] in qcentralizer}
        scalar_commutators = set()
        for g in preimage:
            commutator = lift.table[lift.conjugate(g, x)][lift.inverse[x]]
            assert commutator in center
            scalar_commutators.add(lift.elements[commutator][2])
        expected_scalars = {0, 1, 2} if branch == "translation" else {0}
        assert scalar_commutators == expected_scalars
        class_stabilizer = {c for c in range(3)
                            if lift.class_of[lift.table[center[c]][x]] == lift.class_of[x]}
        assert class_stabilizer == scalar_commutators
        assert len(preimage) == len(actual) * len(scalar_commutators)
        commutator_orders[len(scalar_commutators)] += 1

        if branch == "translation":
            expected = {lift.index[(v[0], v[1], c, 0)]
                        for v in VECTORS if omega(v, (a, b)) == 0 for c in range(3)}
            assert actual == expected
            assert all(lift.table[g][h] == lift.table[h][g]
                       for g, h in product(actual, repeat=2))
            assert all(lift.table[lift.table[g][g]][g] == 0 for g in actual)

    # Check all elements, not only class representatives, in every nontrivial
    # C_m coset.  This also checks the scalar in the normalization formula.
    for j in range(1, m):
        for v in VECTORS:
            candidates = [w for w in VECTORS
                          if add(action(w, j, m), (-w[0], -w[1])) == v]
            assert len(candidates) == 1  # A^j-I is invertible in these cases.
            w = candidates[0]
            normalizer = lift.index[(*w, 0, 0)]
            for c in range(3):
                x = lift.index[(*v, c, j)]
                scalar = (c + 2 * omega(w, v)) % 3
                normalized = lift.index[(0, 0, scalar, j)]
                assert lift.conjugate(normalizer, x) == normalized
                canonical_centralizer = {lift.index[(0, 0, d, k)]
                                         for d in range(3) for k in range(m)}
                assert lift.centralizer(normalized) == canonical_centralizer
                assert {lift.conjugate(normalizer, g) for g in lift.centralizer(x)} == canonical_centralizer
                normalization_checks += 1

    assert branches == Counter(scalar=1, translation=8 // m,
                               nonidentity_coset=m - 1)
    summary = {
        "m": m,
        "sl3_lift_order": lift.order,
        "finite_conjugacy_classes": len(lift.classes),
        "projective_conjugacy_classes": len(quotient.classes),
        "mu3_class_orbit_lengths": dict(sorted(Counter(map(len, central_orbits)).items())),
        "branches": dict(branches),
        "scalar_commutator_orders": dict(sorted(commutator_orders.items())),
        "finite_centralizer_orders": {"scalar": 27 * m, "translation": 9,
                                      "nonidentity_coset": 3 * m if m > 1 else None},
        "lambda_identifications": {"scalar": "none", "translation": "mu3",
                                   "nonidentity_coset": "none" if m > 1 else None},
        "coset_normalizations_checked": normalization_checks,
    }
    return lift, summary


def verify_cyclotomic_matrices(groups):
    """Use exact algebraic-number arithmetic in Q[zeta]/(zeta^2+zeta+1)."""
    field = sp.QQ.algebraic_field((-1 + sp.sqrt(3) * sp.I) / 2)
    zeta = field.from_sympy((-1 + sp.sqrt(3) * sp.I) / 2)
    zero, one = field.zero, field.one
    assert zeta * zeta + zeta + one == zero
    identity = tuple(tuple(one if i == j else zero for j in range(3)) for i in range(3))

    def multiply(left, right):
        return tuple(tuple(sum((left[i][k] * right[k][j] for k in range(3)), zero)
                           for j in range(3)) for i in range(3))

    def scale(c, matrix):
        return tuple(tuple(c * entry for entry in row) for row in matrix)

    def power(matrix, n):
        result = identity
        for _ in range(n):
            result = multiply(result, matrix)
        return result

    def determinant(matrix):
        a, b, c = matrix[0]
        d, e, f = matrix[1]
        g, h, i = matrix[2]
        return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)

    xmat = tuple(tuple(one if i == (j + 1) % 3 else zero for j in range(3)) for i in range(3))
    zmat = tuple(tuple(zeta ** i if i == j else zero for j in range(3)) for i in range(3))
    jmat = tuple(tuple(one if i == -j % 3 else zero for j in range(3)) for i in range(3))
    fourier = tuple(tuple(zeta ** ((i * j) % 3) for j in range(3)) for i in range(3))
    pmat = scale(one / (one + 2 * zeta), fourier)
    assert multiply(zmat, xmat) == scale(zeta, multiply(xmat, zmat))
    assert power(xmat, 3) == power(zmat, 3) == identity
    assert determinant(pmat) == one
    assert power(pmat, 2) == scale(-one, jmat)
    assert power(pmat, 4) == identity and power(pmat, 2) != identity
    assert multiply(multiply(pmat, xmat), power(pmat, 3)) == zmat
    assert multiply(multiply(pmat, zmat), power(pmat, 3)) == power(xmat, 2)
    dmat = {v: scale(zeta ** ((2 * v[0] * v[1]) % 3),
                    multiply(power(xmat, v[0]), power(zmat, v[1]))) for v in VECTORS}
    for v, w in product(VECTORS, repeat=2):
        assert multiply(dmat[v], dmat[w]) == scale(zeta ** (2 * omega(v, w) % 3), dmat[add(v, w)])
    for v in VECTORS:
        assert multiply(multiply(pmat, dmat[v]), power(pmat, 3)) == dmat[action(v, 1, 4)]

    orders, multiplication_checks = [], 0
    for m, group in groups.items():
        matrices = [scale(zeta ** c, multiply(dmat[(a, b)], power(pmat, 4 // m * j)))
                    for a, b, c, j in group.elements]
        assert len(set(matrices)) == group.order
        assert all(determinant(matrix) == one for matrix in matrices)
        generators = [group.index[x] for x in [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0)]]
        if m > 1:
            generators.append(group.index[(0, 0, 0, 1)])
        assert len(group.generated_by(generators)) == group.order
        # Checking left multiplication by every generator on every element
        # certifies the complete multiplication law of this representation.
        for g, h in product(generators, range(group.order)):
            assert multiply(matrices[g], matrices[h]) == matrices[group.table[g][h]]
            multiplication_checks += 1
        orders.append(len(set(matrices)))
    return {"field": "Q(zeta_3)", "faithful_sl3_lift_orders": orders,
            "weyl_products_checked": 81, "fourier_conjugations_checked": 9,
            "generator_products_checked": multiplication_checks,
            "fourier_det": 1, "fourier_order": 4, "fourier_square": "-J"}


def verify_polynomial_identities():
    # With f=diag(F,1), the relation (1 tensor f^-1)(z tensor x-x tensor z)
    # can be rewritten as z tensor x-F(x) tensor z.  Clear det(F) to check
    # this for a genuinely symbolic invertible 3 by 3 matrix, without samples.
    fmat = sp.Matrix(3, 3, sp.symbols("f0:9"))
    determinant = fmat.det()
    inverse_numerator = sp.diag(fmat.adjugate(), determinant)
    mixed = sp.zeros(16, 3)
    expected = sp.zeros(16, 3)
    for i in range(3):
        mixed[4 * 3 + i, i] = 1
        mixed[4 * i + 3, i] = -1
        expected[4 * 3 + i, i] = 1
        for j in range(3):
            expected[4 * j + 3, i] = -fmat[j, i]
    difference = sp.kronecker_product(sp.eye(4), inverse_numerator) * mixed * fmat - determinant * expected
    assert all(sp.expand(entry) == 0 for entry in difference)

    a, u, v, scale = sp.symbols("A u v t")
    b = v ** 2 - u ** 3 - a * u
    discriminant = sp.expand(4 * a ** 3 + 27 * b ** 2)
    psi3 = sp.expand(3 * u ** 4 + 6 * a * u ** 2 + 12 * b * u - a ** 2)
    assert sp.expand(psi3 - (12 * u * v ** 2 - (3 * u ** 2 + a) ** 2)) == 0
    rescaling = {a: scale ** 4 * a, u: scale ** 2 * u, v: scale ** 3 * v}
    assert sp.expand(discriminant.subs(rescaling, simultaneous=True) - scale ** 12 * discriminant) == 0
    assert sp.expand(psi3.subs(rescaling, simultaneous=True) - scale ** 8 * psi3) == 0

    # The stabilizer of a weighted-projective point is determined by its
    # nonzero-coordinate weights.  All support patterns are inspected; the
    # support {v} is excluded identically by psi3 != 0.
    weights, admissible = {a: 4, u: 2, v: 3}, []
    for size in range(1, 4):
        for support in combinations((a, u, v), size):
            setting = {coordinate: 0 for coordinate in weights if coordinate not in support}
            if discriminant.subs(setting) == 0 or psi3.subs(setting) == 0:
                assert support == (v,)
                continue
            stabilizer = 0
            for coordinate in support:
                stabilizer = gcd(stabilizer, weights[coordinate])
            expected_order = 1 if v in support else (2 if u in support else 4)
            assert stabilizer == expected_order
            admissible.append(stabilizer)
    assert len(admissible) == 6 and set(admissible) == {1, 2, 4}
    return {"twisted_mixed_relation": "z*x=f(x)*z", "symbolic_matrix_entries": 9,
            "weierstrass_weights": {"A": 4, "u": 2, "v": 3, "Delta": 12, "psi3": 8},
            "weierstrass_psi3_identity": True,
            "weighted_support_patterns_checked": 7,
            "weighted_stabilizer_orders": sorted(set(admissible))}


def main():
    groups, summaries = {}, []
    for m in (1, 2, 4):
        groups[m], summary = verify_finite_group(m)
        summaries.append(summary)
    result = {
        "status": "PASS",
        "scope": "exact finite groups, cyclotomic matrices, and polynomial identities; not a geometric proof",
        "groups": summaries,
        "matrices": verify_cyclotomic_matrices(groups),
        "polynomial_identities": verify_polynomial_identities(),
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
