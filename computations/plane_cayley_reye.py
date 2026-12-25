"""Intersection theory for the two degree-ten models of a Reye surface."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from walsh_plane_odd import K, edges, inner, plane_groups, sub


def add(*rows):
    return tuple(sum(col) for col in zip(*rows))


def divs(group):
    """A divisor (a,b) is a times the relative O(1) plus pullback of b."""
    d = group[0]
    h = (2, add(K, d))
    sections = [(1, tuple((x+y)//2 for x, y in zip(d, v))) for v in group]
    a = (6, add(d, d, d, K, K))
    return d, h, sections, a


def intersection(d, x, y, z):
    (r, u), (s, v), (t, w) = x, y, z
    return (r*s*t*inner(d, d)-s*t*inner(d, u)-r*t*inner(d, v)-r*s*inner(d, w)
            + r*inner(v, w)+s*inner(u, w)+t*inner(u, v))


def curve(d, sections, ij, e, a):
    i, _ = ij
    m = sub(d, sections[i][1])
    return inner(a[1], e)-a[0]*inner(m, e)


if __name__ == '__main__':
    d, h, s, a = divs(next(iter(plane_groups().values())))
    print('H^3, H^2 A, H A^2, A^3 on the ruling space:',
          [intersection(d, *((h,)*(3-i)+(a,)*i)) for i in range(4)])
    print('A^3 after the flop:', intersection(d, a, a, a)+28)
