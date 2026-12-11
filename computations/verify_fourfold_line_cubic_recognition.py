"""Exact width-three AS recognition for the specified fourfold-line quotient.

Input: one complete finite period of six independent QQ relations, each
contained in the corresponding eight-dimensional Q(delta). Coefficient
order is xx,xy,xw,xz,yx,...,zz. The theorem, not extrapolation from these
tests, proves that the three finite checks are necessary and sufficient.
"""

import sympy as sp


def word(a, b):
    row = sp.zeros(1, 16)
    row[4 * a + b] = 1
    return row


def bracket(a, b):
    return word(a, b) - word(b, a)


def quotient_relations(delta):
    return sp.Matrix.vstack(
        word(0, 0), word(1, 1), bracket(0, 1),
        bracket(0, 2), bracket(1, 2), bracket(0, 3), bracket(1, 3),
        bracket(3, 2) + delta * word(0, 1),
    )


def cubic_matrix(left, right):
    return sp.kronecker_product(left.T, sp.eye(4)).row_join(
        sp.kronecker_product(sp.eye(4), right.T)
    )


def recognize_fourfold_lift(relations, deltas):
    """Recognize after checking the exact specified quotient and full period."""
    relations = tuple(sp.Matrix(r) for r in relations)
    deltas = tuple(sp.sympify(d) for d in deltas)
    if not relations or len(relations) != len(deltas):
        raise ValueError("provide the entire same nonempty period of relations and deltas")
    if any(r.shape != (6, 16) for r in relations):
        raise ValueError("six rows in the sixteen ordered quadratic monomials required")
    if any(v.is_Rational is not True for r in relations for v in r) or any(
        d.is_Rational is not True for d in deltas
    ):
        raise ValueError("coefficients must be exact rational numbers")
    outside = [j for j in range(16) if j not in (0, 1, 4, 5)]
    binary = []
    for i, (r, delta) in enumerate(zip(relations, deltas, strict=True)):
        q = quotient_relations(delta)
        if r.rank() != 6 or q.col_join(r).rank() != 8:
            raise ValueError(f"phase{i} is not a six-space contained in Q(delta)")
        kernel = r[:, outside].T.nullspace()
        if len(kernel) != 1:
            return {"as_regular": False, "failed": "binary-line-dimension", "phase": i}
        pure = kernel[0].T * r
        assert pure[1] == -pure[4]
        det = pure[0] * pure[5] - pure[1] * pure[4]
        if det == 0:
            return {"as_regular": False, "failed": "degenerate-binary-line", "phase": i}
        binary.append(tuple(pure[j] for j in (0, 1, 4, 5)))
    ranks = tuple(cubic_matrix(r, relations[(i + 1) % len(relations)]).rank()
                  for i, r in enumerate(relations))
    assert all(r >= 44 for r in ranks)
    return {
        "as_regular": all(r == 44 for r in ranks),
        "cubic_dimensions": tuple(64 - r for r in ranks),
        "binary_lines": tuple(binary),
        "period_checked": len(relations),
        "criterion": "thm:fourfold-line-cubic-recognition",
    }


def six(binary, corrections=None, curvature=None):
    corrections = corrections or [sp.zeros(1, 16)] * 4
    curvature = sp.zeros(1, 16) if curvature is None else curvature
    return sp.Matrix.vstack(binary, *[
        bracket(a, s) - p for (a, s), p in zip(
            [(0, 2), (1, 2), (0, 3), (1, 3)], corrections, strict=True
        )
    ], bracket(3, 2) - curvature)


def main():
    x2, y2, c = word(0, 0), word(1, 1), bracket(0, 1)
    for delta in (sp.Rational(0), sp.Rational(7, 3)):
        r = six(c, curvature=-delta * word(0, 1))
        result = recognize_fourfold_lift((r,), (delta,))
        assert result["as_regular"] and result["cubic_dimensions"] == (20,)
    print("PASS: constant Ore inputs, including delta0 and nonzero rational delta", flush=True)

    delta, gamma = sp.Rational(2), sp.Rational(3)
    relations = tuple(six(x2 - y2, curvature=
        -delta / 2 * (word(0, 1) + word(1, 0)) + sign * gamma * c
    ) for sign in (1, -1))
    result = recognize_fourfold_lift(relations, (delta, delta))
    assert result["as_regular"] and result["cubic_dimensions"] == (20, 20)
    # Rescale/recombine relations: the test concerns subspaces, not rows.
    change = sp.eye(6)
    change[0, 5], change[2, 1], change[4, 4] = 2, -3, 5
    assert recognize_fourfold_lift(tuple(change * r for r in relations),
                                  (delta, delta))["as_regular"]
    print("PASS: alternating symmetric input, both phases and relation-basis changes", flush=True)

    corrections = (x2, sp.zeros(1, 16), y2, sp.zeros(1, 16))
    failed = recognize_fourfold_lift((six(c, corrections),), (0,))
    assert not failed["as_regular"] and failed["cubic_dimensions"] == (19,)
    changing = (six(c), six(x2 - y2))
    failed = recognize_fourfold_lift(changing, (0, 0))
    assert not failed["as_regular"] and failed["cubic_dimensions"] == (18, 18)
    print("PASS: noncommuting derivations and changing binary lines fail cubics", flush=True)

    # (x-y)(x+y)=0 is triangular PBW with cubic dimension20, but is not AS.
    degenerate = six(x2 - y2 + c)
    assert cubic_matrix(degenerate, degenerate).rank() == 44
    failed = recognize_fourfold_lift((degenerate,), (0,))
    assert not failed["as_regular"] and failed["failed"] == "degenerate-binary-line"
    rank_two = sp.Matrix.vstack(x2, y2, bracket(0, 2), bracket(1, 2),
                               bracket(0, 3), bracket(1, 3))
    failed = recognize_fourfold_lift((rank_two,), (0,))
    assert failed["failed"] == "binary-line-dimension"
    print("PASS: cubic-correct rank-one relation excluded; binary rank-two excluded", flush=True)

    try:
        recognize_fourfold_lift((six(c),), (sp.Float(0),))
    except ValueError:
        pass
    else:
        raise AssertionError("floating point input accepted")
    try:
        recognize_fourfold_lift((six(c),), (1,))
    except ValueError:
        pass
    else:
        raise AssertionError("wrong quotient delta accepted")
    print("PASS: approximate coefficients and quotient mismatch rejected", flush=True)


if __name__ == "__main__":
    main()
