"""Six reducible fibers and sections of a weak del Pezzo of type A1."""
from collections import Counter
from itertools import combinations

SIX = range(6)
ALL = range(64)
ODD_SURFACE = tuple(a for a in ALL if a.bit_count() % 2 == 0)
EVEN_SURFACE = tuple(a for a in ALL if a.bit_count() % 2 == 1)


def section(a):
    """Coefficients in the basis of F1: negative section, fiber, six exceptional curves."""
    assert a in ODD_SURFACE
    return (1, a.bit_count()//2)+tuple(-((a >> i) & 1) for i in SIX)


def component(i, choice):
    sign = 1 if not choice else -1
    return (0, int(choice))+tuple(sign*int(j == i) for j in SIX)


def product(a, b):
    return -a[0]*b[0]+a[0]*b[1]+a[1]*b[0]-sum(x*y for x, y in zip(a[2:], b[2:]))


D = (2, 2)+(-1,)*6
H = (2, 3)+(-1,)*6


def intersections():
    return Counter(product(section(a), section(b)) for a, b in combinations(ODD_SURFACE, 2))


if __name__ == "__main__":
    print("D^2, H^2, D.H", product(D, D), product(H, H), product(D, H))
    print("sections and intersections", len(ODD_SURFACE), intersections())
