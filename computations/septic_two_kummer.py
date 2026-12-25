"""The four-section Kummer fibration, with its I2 and I4 configurations."""
from itertools import combinations

import sympy as sp


def profiles(bad):
    # K is represented by binary labels 0,1,2,3.
    r = len(bad)
    assert len(set(bad)) == r and set(bad) <= {1, 2, 3}
    configs = [(0, 0, 0, 0)]*(12-4*r)
    for k in bad:
        configs.extend([tuple(0 if b in (0, k) else 2 for b in range(4))]*2)
    return configs


def cycle(n):
    # Opposite components for the split pair of sections in I4.
    m = sp.zeros(n)
    for i in range(n):
        m[i, i] = -2
        for s in (-1, 1):
            m[i, (i+s) % n] += 1
    return m


def pencil_action():
    # Projective action on the section space and the six fixed points.
    z = sp.symbols("z")
    a = sp.diag(-1, 1)
    b = sp.Matrix([[0, 1], [1, 0]])
    assert a*b == -b*a
    forms = []
    for m in (a, b, a*b):
        t = m*sp.Matrix([z, 1])
        forms.append(sp.expand(t[0]-z*t[1]))
    return forms


def euler(bad):
    return sum(4 if 2 in v else 2 for v in profiles(bad))


if __name__ == "__main__":
    print(pencil_action())
    for r in range(4):
        for bad in combinations((1, 2, 3), r):
            print(bad, len(profiles(bad)), euler(bad))
