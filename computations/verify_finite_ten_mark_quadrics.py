"""Check the minor degrees, Hilbert--Burch identities and mixed degree budgets."""
from itertools import combinations_with_replacement, product

import sympy as sp


def check_minors():
    x, y, z, w = sp.symbols("x y z w")
    columns = sp.Matrix([[x, y], [y, z], [z, w]])
    quadrics = sp.Matrix([
        columns.extract([1, 2], [0, 1]).det(),
        -columns.extract([0, 2], [0, 1]).det(),
        columns.extract([0, 1], [0, 1]).det(),
    ])
    assert (columns.T * quadrics).applyfunc(sp.expand) == sp.zeros(2, 1)
    s, t = sp.symbols("s t")
    point = dict(zip([x, y, z, w], [s**3, s**2*t, s*t**2, t**3]))
    assert quadrics.subs(point).applyfunc(sp.expand) == sp.zeros(3, 1)
    assert 3 * 9 > 24 and 2 * 9 == 18 and (12 - 9) // 2 == 1
    for degree in [3, 4]:
        marks = 3 * degree + 1
        assert 2 * marks > 6 * degree
        assert (4 * degree - marks) // 2 == 1


def check_eight_binary_marks():
    # This is a restricted symmetric matrix, without a finite-window existence assertion.
    t = sp.symbols("t")
    entries = [t**2 - j for j in range(1, 5)]
    divisor = sp.prod(entries)
    assert sp.degree(divisor) == 8 and sp.gcd(divisor, sp.diff(divisor, t)) == 1
    sextics = [sp.cancel(divisor / entry) for entry in entries]
    assert all(sp.degree(f) == 6 for f in sextics)
    assert sp.expand(sp.prod(sextics) - divisor**3) == 0
    for i, entry in enumerate(entries):
        adj_entry = sp.prod(f for j, f in enumerate(sextics) if i != j)
        assert sp.expand(adj_entry - divisor**2 * entry) == 0
        assert sp.gcd(sextics[i], entry) == 1
        assert all(sp.rem(f, entry, t) == 0 for j, f in enumerate(sextics) if i != j)


def check_degree_budgets():
    triples = list(combinations_with_replacement(range(3, 12), 3))
    assert [entry for entry in triples if sum(entry) == 14-(4+1)] == [(3, 3, 3)]
    assert [entry for entry in triples if sum(entry) in (9, 10)] == [(3, 3, 3), (3, 3, 4)]
    assert 14-4 == 10
    assert 20 - 2 - 3 - 5 == 10
    assert 17-5 == 12 and 3*4+1 == 2*8-3
    assert 8 + 3 < 12 and 13 % 2 == 1
    assert sum([1, 3, 4]) == 8 < 14-(1+1+2)
    assert [bs for bs in combinations_with_replacement(range(2, 10), 3)
            if sum(bs) == 10 and bs[1] >= 3] == [(2, 3, 5), (2, 4, 4), (3, 3, 4)]


def check_all_special_images():
    # (vanishing order, exclusion budget, possible local cokernel lengths)
    types = [(k, 1, [k]) for k in (1, 2, 3)]
    types += [(k, 3, list(range(k + 1, 2*k + 1))) for k in (1, 2, 3)]
    types += [(k, 3, [2*k]) for k in (2, 3)]
    by_case = {}
    for count in (1, 2, 3):
        for values in combinations_with_replacement(types, count):
            if sum(v[0] for v in values) != 3:
                continue
            budget = sum(v[1] for v in values)
            case = 0 if all(v[1] == 1 for v in values) else budget
            for losses in product(*(v[2] for v in values)):
                for bs in combinations_with_replacement(range(1, 12), 3):
                    if sum(bs) != 14 - sum(losses) or bs[0] + bs[1] < 4:
                        continue
                    if budget <= 4 and bs[0] < 3:
                        continue
                    if budget == 5 and (bs[0] < 2 or bs[1] < 3):
                        continue
                    if budget <= 7 and bs[0] == 1 and bs != (1, 3, 4):
                        continue
                    by_case.setdefault(case, set()).add(bs)
    assert {k: len(v) for k, v in by_case.items()} == {0: 2, 3: 2, 4: 2, 5: 3, 6: 6, 7: 3, 9: 3}
    assert len(set.union(*by_case.values())) == 11


if __name__ == "__main__":
    check_minors()
    check_eight_binary_marks()
    check_degree_budgets()
    check_all_special_images()
    print("Verified minor degrees, twisted cubic syzygies, and mixed Smith degree budgets.")
