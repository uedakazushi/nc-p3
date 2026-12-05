"""Saturate central-quotient relation matrices along the sampled residual jets."""

from functools import cache
from itertools import product

import numpy as np

from verify_double_binary_quartic_center_second_order import P, center, main, mul, reduce_units


def saturated_projection(equations):
    """Use one digit of precision per division stage, never dividing a unit row."""
    precision = len(equations)
    used = 0
    while True:
        rows, pivots = reduce_units(equations)
        residual = rows[:, len(pivots):]
        if not residual.any():
            break
        assert not residual[0].any() and len(rows) > 1
        equations = rows[:-1].copy()
        equations[:, len(pivots):] = residual[1:]
        used += 1
    free = sorted(set(range(rows.shape[2])) - set(pivots))
    projection = np.zeros((precision - used, len(free), rows.shape[2]), dtype=np.int64)
    projection[0, :, free] = np.eye(len(free), dtype=np.int64)
    projection[:, :, pivots] = -rows[:, :len(pivots), free].transpose(0, 2, 1) % P
    return projection, free, used


def cut_rules(tensors):
    equations, pivots, words = center(tensors, with_words=True)
    assert len(pivots) == 135 and not equations[:, 135:].any()
    free = sorted(set(range(140)) - set(pivots))
    sections = np.zeros((len(tensors), 140, 5), dtype=np.int64)
    sections[0, free] = np.eye(5, dtype=np.int64)
    sections[:, pivots] = -equations[:, :135, free] % P

    rules = {}
    for start in range(4):
        axes = (0,) + tuple(1 + (start + j) % 4 for j in range(4))
        cut = tensors.reshape((-1, 4, 4, 4, 4)).transpose(axes).reshape(-1, 16, 16)
        rows, pivots = reduce_units(cut.transpose(0, 2, 1))
        assert len(pivots) == 6 and not rows[:, 6:].any()
        rules[start] = [
            {divmod(j, 4): row[:, j] for j in range(16) if row[:, j].any()}
            for row in rows[:, :6].transpose(1, 0, 2)
        ]
        for section in sections.transpose(2, 0, 1):
            rules[start].append({
                w: section[:, 35 * start + j]
                for j, w in enumerate(words[start, 4])
                if section[:, 35 * start + j].any()
            })
        rules[start] = [rule for rule in rules[start] if rule]
    return rules


def check_jet(tensors, *, bound=7):
    rules = cut_rules(tensors)
    precision = len(tensors)
    basis = {(start, 0): [()] for start in range(4)}
    prefix = {}

    @cache
    def image(start, word, digits):
        if not word:
            unit = np.zeros((digits, 1), dtype=np.int64)
            unit[0, 0] = 1
            return unit
        mat = prefix[start, len(word), word[0]][:digits]
        return mul(mat, image((start + 1) % 4, word[1:], digits), np.matmul)

    table = []
    for degree in range(1, bound + 1):
        losses = []
        for start in range(4):
            next_start = (start + 1) % 4
            tails = basis[next_start, degree - 1]
            width = len(tails)
            columns = [(letter,) + tail for letter in range(4) for tail in tails]
            rows = []
            for rule in rules[start]:
                size = len(next(iter(rule)))
                if size > degree:
                    continue
                for tail in basis[(start + size) % 4, degree - size]:
                    row = np.zeros((precision, len(columns)), dtype=np.int64)
                    for word, coeff in rule.items():
                        letter = word[0]
                        row[:, letter * width : (letter + 1) * width] += mul(
                            coeff[:precision], image(next_start, word[1:] + tail, precision),
                            np.multiply,
                        )
                    rows.append(row % P)
            equations = np.stack(rows, axis=1) if rows else np.zeros(
                (precision, 0, len(columns)), dtype=np.int64)
            projection, free, loss = saturated_projection(equations)
            losses.append(loss)
            basis[start, degree] = [columns[j] for j in free]
            for letter in range(4):
                prefix[start, degree, letter] = projection[:, :, letter * width : (letter + 1) * width]
        precision -= max(losses)
        dimensions = tuple(len(basis[i, degree]) for i in range(4))
        table.append(dimensions)
        print("Degree", degree, "dimensions", dimensions,
              "losses", losses, "remaining precision", precision, flush=True)
    return table


def check_short_jet(tensors):
    table = check_jet(tensors)
    assert table[4] == (36,) * 4
    assert sorted(table[5]) == [41, 41, 42, 42]
    assert sorted(table[6]) == [58, 59, 62, 64]


if __name__ == "__main__":
    main(check_short_jet)
