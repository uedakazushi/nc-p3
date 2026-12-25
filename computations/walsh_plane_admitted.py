"""Brauer classes represented after the four obstruction tests in rank nine."""

from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from walsh_plane_bitangents import form, space
from walsh_plane_walls import strata, wall_table


def trivial_block(t):
    roots, curves, _ = strata()
    parity = (1+t) % 2
    all_d = {d for d in range(128) if d.bit_count() % 2 == parity}
    if t < 3:
        return 0
    removed = set()
    for (row, dd), bb in wall_table().items():
        if row == 'I' and 2-4*t in bb:
            removed.update({0: {0}, -8: roots, -6: curves}[dd])
    assert removed <= all_d
    return 2*len(all_d - removed)


def distribution(t):
    roots, curves, _ = strata()
    if t == 1:
        blocks = Counter()
        for d in range(128):
            if d == 0 or d in curves:
                blocks[0] += 64
            elif d in roots:
                blocks[64] += 64
            else:
                blocks[128] += 64
        return blocks
    if t == 2:
        blocks = Counter({128: 127*64})
        blocks.update(128*form(min(curves), z) for z in space())
        return blocks
    return Counter([128]*8191+[trivial_block(t)])


def row(t):
    counts = distribution(t)
    return (counts[0], sum(n for k, n in counts.items() if 0 < k < 128), counts[128],
            trivial_block(t), sum(n*k for k, n in counts.items()))


if __name__ == '__main__':
    for t in range(1, 9):
        print(t, row(t))
