#!/usr/bin/env python3
"""Exact PBW checks for skew Koszul return certificates.

2026-12-01 / v1. Python standard library only.

Conventions: x_j*x_i = q_ij*x_i*x_j for i < j, ordered PBW monomials
x_0^a0 ... x_3^a3, mu(x_i)=m_i*x_i with m_i=product_k q_ki.
The return product of degrees p and q is a *_ret b = a*mu^p(b).
Thus z_i is x_i^4 of return degree one; its left action is x_i^4*mu(-).
The common scalar in z_j*z_i = alpha_ji*z_i*z_j is
q_ij^16*(m_i/m_j)^4. Vertex shifts do not alter this scalar.

For the CY example and a genuinely twisted six-parameter example, all four
prefix slices K_j(j), in all sixteen corners, are checked by their actual
PBW multidegree blocks. Each block has at most sixteen basis vectors.
The code checks d^2=0 and an explicit contracting homotopy whenever a cut
monomial divides the multidegree; the remaining blocks give H^0 only.
It also checks the actual cone chain maps, right B-linearity, and powers.
For m=2 every possible divisible-subset pattern is checked, with additional
exponents in the uncut variables. No dense path-space matrices are built.

This is an exact finite verification of these specified examples and
formulas, not a formal proof of the general theorem. It does not calculate
F^4(B), certify a new AS branch, or search for commuting/skew-commuting
elements in an unrecognized Frobenius candidate. The known quantum AS
examples supply the interpretation of the return algebra. Generic Ext
calculations remain in computations/two_window_ext.py.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


ZERO = (0, 0, 0, 0)
PAIRS = tuple(combinations(range(4), 2))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def unit_word(i, exponent=1):
    return tuple(exponent if k == i else 0 for k in range(4))


def monomials(degree):
    if degree < 0:
        return
    for a in range(degree + 1):
        for b in range(degree - a + 1):
            for c in range(degree - a - b + 1):
                yield (a, b, c, degree - a - b - c)


def subsets(items):
    return tuple(
        subset
        for size in range(len(items) + 1)
        for subset in combinations(items, size)
    )


def accumulate(vector, index, value):
    total = vector.get(index, Q(0)) + value
    if total:
        vector[index] = total
    else:
        vector.pop(index, None)


class QuantumReturn:
    def __init__(self, parameters):
        assert len(parameters) == 6 and all(parameters)
        self.q = [[Q(1) for _ in range(4)] for _ in range(4)]
        for (i, j), value in zip(PAIRS, parameters):
            self.q[i][j] = Q(value)
            self.q[j][i] = 1 / Q(value)
        self.mu = tuple(
            self.q[0][i] * self.q[1][i] * self.q[2][i] * self.q[3][i]
            for i in range(4)
        )
        assert self.mu[0] * self.mu[1] * self.mu[2] * self.mu[3] == 1
        self.alpha = [[Q(1) for _ in range(4)] for _ in range(4)]
        for i, j in PAIRS:
            self.alpha[j][i] = self.q[i][j] ** 16 * (self.mu[i] / self.mu[j]) ** 4
            self.alpha[i][j] = 1 / self.alpha[j][i]
        self.weight_powers = {}

    def pbw(self, a, b):
        """Coefficient of x^(a+b) in the ordinary product x^a*x^b."""
        result = Q(1)
        for i, j in PAIRS:
            result *= self.q[i][j] ** (a[j] * b[i])
        return result

    def mu_coefficient(self, a):
        result = Q(1)
        for value, exponent in zip(self.mu, a):
            result *= value ** exponent
        return result

    def return_product(self, a, degree_a, b):
        return self.pbw(a, b) * self.mu_coefficient(b) ** degree_a

    def power_coefficient(self, i, power):
        return self.mu[i] ** (2 * power * (power - 1))

    def powered_alpha(self, j, i, power):
        return self.alpha[j][i] ** (power * power)

    def left(self, i, power, a):
        """Actual left multiplication by z_i^power on a PBW monomial.

        Precomputed powers only accelerate the exact rational coefficient;
        check_products compares this formula with repeated return products.
        """
        key = (i, power)
        if key not in self.weight_powers:
            weights = tuple(
                self.mu[k] ** power
                * (self.q[k][i] ** (4 * power) if k < i else 1)
                for k in range(4)
            )
            self.weight_powers[key] = [[Q(1)] for _ in range(4)], weights
        tables, weights = self.weight_powers[key]
        result = self.power_coefficient(i, power)
        for k, exponent in enumerate(a):
            while len(tables[k]) <= exponent:
                tables[k].append(tables[k][-1] * weights[k])
            result *= tables[k][exponent]
        return result

    def word_in_block(self, beta, subset, power):
        selected = set(subset)
        a = tuple(beta[i] - (4 * power if i in selected else 0) for i in range(4))
        assert min(a) >= 0
        return a

    def edge(self, beta, subset, removed, power):
        """K_I -> K_(I without removed), including the Koszul sign."""
        position = subset.index(removed)
        coefficient = Q((-1) ** position)
        for earlier in subset[:position]:
            coefficient *= self.powered_alpha(removed, earlier, power)
        return coefficient * self.left(
            removed, power, self.word_in_block(beta, subset, power)
        )


def check_products(algebra):
    """Product order, right linearity, and the nontrivial power normalization."""
    words = (ZERO, (1, 0, 0, 0), (0, 1, 1, 0), (2, 1, 0, 3), (1, 2, 3, 1))
    short = tuple(unit_word(i) for i in range(4)) + ((1, 1, 0, 0), (0, 0, 1, 2))
    for a, b, c in product(words[:3], repeat=3):
        for p, q in product(range(3), repeat=2):
            lhs = algebra.return_product(a, p, b) * algebra.return_product(add(a, b), p + q, c)
            rhs = algebra.return_product(b, q, c) * algebra.return_product(a, p, add(b, c))
            assert lhs == rhs

    for power in (1, 2, 3):
        for i in range(4):
            coefficient, word = Q(1), ZERO
            for n in range(power):
                coefficient *= algebra.return_product(word, n, unit_word(i, 4))
                word = add(word, unit_word(i, 4))
            assert coefficient == algebra.power_coefficient(i, power)
            for a in words:
                actual = coefficient * algebra.return_product(word, power, a)
                assert actual == algebra.left(i, power, a)
        for i, j in PAIRS:
            common = algebra.power_coefficient(i, power) * algebra.power_coefficient(j, power)
            ji = common * algebra.return_product(unit_word(j, 4 * power), power, unit_word(i, 4 * power))
            ij = common * algebra.return_product(unit_word(i, 4 * power), power, unit_word(j, 4 * power))
            assert ji == algebra.powered_alpha(j, i, power) * ij

    # In return degree n, right B multiplication is a*mu^n(b).
    # Its degree changes to n+power after multiplication by z_i^power.
    for power, n, i, a, b in product((1, 2), range(4), range(4), words, short):
        lhs = algebra.return_product(a, n, b) * algebra.left(i, power, add(a, b))
        rhs = algebra.left(i, power, a) * algebra.return_product(
            add(a, unit_word(i, 4 * power)), n + power, b
        )
        assert lhs == rhs


def check_block(algebra, prefix, power, beta, statistics):
    """Check the actual differential and contraction on one PBW block."""
    eligible = tuple(i for i in range(prefix) if beta[i] >= 4 * power)
    basis = subsets(eligible)
    differentials = {}
    for subset in basis:
        edges = {}
        for removed in subset:
            face = tuple(i for i in subset if i != removed)
            edges[face] = algebra.edge(beta, subset, removed, power)
        differentials[subset] = edges

    def differential(vector):
        result = {}
        for subset, coefficient in vector.items():
            for face, value in differentials[subset].items():
                accumulate(result, face, coefficient * value)
        return result

    for subset in basis:
        assert not differential(differentials[subset])
    statistics['blocks'] += 1
    statistics['basis_vectors'] += len(basis)
    statistics['d2_columns'] += len(basis)
    statistics['largest_block'] = max(statistics['largest_block'], len(basis))

    if not eligible:
        assert basis == ((),) and not differentials[()]
        return 1

    pivot = eligible[0]

    def homotopy(vector):
        result = {}
        for subset, coefficient in vector.items():
            if pivot in subset:
                continue
            enlarged = tuple(sorted((*subset, pivot)))
            value = coefficient / differentials[enlarged][subset]
            accumulate(result, enlarged, value)
        return result

    for subset in basis:
        total = differential(homotopy({subset: Q(1)}))
        for face, value in homotopy(differentials[subset]).items():
            accumulate(total, face, value)
        assert total == {subset: Q(1)}  # d*h + h*d = identity, including H^0.
    statistics['contracted_blocks'] += 1
    return 0


def check_chain_map(algebra, prefix, power, beta, statistics):
    """Check the prefix-to-next-prefix map and its actual cone entries."""
    assert prefix < 4
    new = prefix
    target_beta = add(beta, unit_word(new, 4 * power))
    eligible = tuple(i for i in range(prefix) if beta[i] >= 4 * power)

    def coefficient(subset):
        result = algebra.left(new, power, algebra.word_in_block(beta, subset, power))
        for i in subset:
            result *= algebra.powered_alpha(new, i, power)
        return result

    for subset in subsets(eligible):
        enlarged = (*subset, new)
        # The off-diagonal cone entry has the total-complex sign (-1)^|I|.
        assert algebra.edge(target_beta, enlarged, new, power) == (-1) ** len(subset) * coefficient(subset)
        for removed in subset:
            face = tuple(i for i in subset if i != removed)
            lhs = coefficient(subset) * algebra.edge(target_beta, subset, removed, power)
            rhs = algebra.edge(beta, subset, removed, power) * coefficient(face)
            assert lhs == rhs
            # The remaining cone edges are the original prefix differential.
            assert algebra.edge(target_beta, enlarged, removed, power) == algebra.edge(beta, subset, removed, power)
            statistics['chain_squares'] += 1
    statistics['chain_blocks'] += 1


def path_dimension(degree):
    return comb(degree + 3, 3) if degree >= 0 else 0


def check_all_r1_corners(algebra):
    """All sixteen corners, all prefixes, sharing identical multidegree blocks."""
    statistics = Counter()
    columns = []
    for prefix in range(5):
        counts = {}
        # Corner (s,t) uses path degree 4*prefix+t-s. Equal differences
        # have identical PBW blocks; we verify each block once, then use
        # its result in every corner with that difference.
        for degree in range(max(0, 4 * prefix - 3), 4 * prefix + 4):
            count = 0
            for beta in monomials(degree):
                count += check_block(algebra, prefix, 1, beta, statistics)
                if prefix < 4:
                    check_chain_map(algebra, prefix, 1, beta, statistics)
            counts[degree] = count
        corner = [[counts.get(4 * prefix + t - s, 0) for t in range(4)] for s in range(4)]
        for s, t in product(range(4), repeat=2):
            expected = sum(
                (-1) ** p * comb(prefix, p) * path_dimension(4 * (prefix - p) + t - s)
                for p in range(prefix + 1)
            )
            assert corner[s][t] == expected
        columns.append(tuple(sum(row) for row in corner))
        if prefix == 4:
            assert all(value == 0 for row in corner for value in row)
    assert columns == [
        (35, 15, 5, 1),
        (260, 180, 116, 68),
        (480, 416, 352, 288),
        (256, 256, 256, 256),
        (0, 0, 0, 0),
    ]
    assert statistics['largest_block'] == 16
    return columns, statistics


def check_power_two_blocks(algebra):
    """Every eligible-subset pattern, with nontrivial PBW coefficient weights."""
    statistics = Counter()
    for prefix in range(5):
        for chosen in subsets(tuple(range(prefix))):
            for offsets in ((0, 0, 0, 0), (1, 3, 2, 4), (7, 6, 5, 3)):
                beta = tuple(offsets[i] + (8 if i in chosen else 0) for i in range(4))
                assert tuple(i for i in range(prefix) if beta[i] >= 8) == chosen
                assert check_block(algebra, prefix, 2, beta, statistics) == (not chosen)
                if prefix < 4:
                    check_chain_map(algebra, prefix, 2, beta, statistics)
    assert statistics['largest_block'] == 16
    return statistics


def main():
    cases = (
        ('CY eta=2 (non-PI)', (2, Q(1, 2), 1, 2, 1, 1)),
        ('six parameters (2,3,5,7,11,13)', (2, 3, 5, 7, 11, 13)),
    )
    for name, parameters in cases:
        algebra = QuantumReturn(parameters)
        if name.startswith('CY'):
            assert algebra.mu == (1, 1, 1, 1)
            assert algebra.alpha[1][0] == 2 ** 16
        else:
            assert algebra.mu == (Q(1, 30), Q(2, 77), Q(21, 13), Q(715))
            assert algebra.alpha[1][0] != 2 ** 16  # Omitting mu gives the wrong scalar.
        check_products(algebra)
        columns, full = check_all_r1_corners(algebra)
        powered = check_power_two_blocks(algebra)
        print(f'PASS {name}: mu={algebra.mu}', flush=True)
        print(f'  r=1: all 16 corners and four prefixes; {dict(full)}', flush=True)
        print(f'  dimensions G0..G4={columns}', flush=True)
        print(f'  powers m=2: alpha^(m^2), all divisible subsets; {dict(powered)}', flush=True)
    print('PASS exact PBW products, right B-linearity, cone chain maps, d^2, and contractions.', flush=True)
    print('Scope: specified quantum examples only; F^4(B) and new-candidate recognition are not computed.', flush=True)


if __name__ == '__main__':
    main()
