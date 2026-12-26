"""Exact projective incidence tests for the two lifts of the Prym double divisor."""
from fractions import Fraction
from itertools import combinations, product


def mul(a, b):
    x, y, z, w = a
    p, q, r, t = b
    return x*p+y*r, x*q+y*t, z*p+w*r, z*q+w*t


def data(a, b):
    # Ratios a,b,-1/a,-1/b. The involution exchanges opposite vertices.
    z = (1, a, a*b, -b)
    s = (z[2]-z[1]*z[3])/(1+z[2]-z[1]-z[3])
    f = z[2]-s*(1+z[2])
    assert s*s+f and s and f
    return z, (s, f, 1, -s)


def klein(r, t):
    """The three fixed-point-free permutations of the four branch points."""
    return (0, r*t, 1, 0), (t, -r*t, 1, -t), (r, -r*t, 1, -r)


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return b*z-c*y, c*x-a*z, a*y-b*x


def det3(rows):
    x, y, z = rows
    return sum(i*j for i, j in zip(cross(x, y), z))


def self_test(a, b):
    z, h = data(a, b)
    forms = []
    for i, r in enumerate(z):
        triples = []
        for mat in klein(r, z[(i+1) % 4]):
            x, y, u, v = mat if i % 2 == 0 else mul(mul(h, mat), h)
            assert x == -v and x*v != y*u
            triples.append((u, -x, -y))
        forms.append(triples)
    triples, pairs = 0, 0
    for three in combinations(forms, 3):
        for rows in product(*three):
            assert det3(rows)
            triples += 1
    for two in combinations(forms, 2):
        # A pair (X,Y,Z) is represented by the quadratic Z*t^2-Y*t+X.
        roots = [cross(i, j) for i, j in product(*two)]
        for x, y, u in roots:
            assert y*y != 4*x*u
        for p, q in combinations(roots, 2):
            # Vanishing of the resultant is equivalent to a common linear factor.
            x, y, u = cross(p, q)
            assert y*y != x*u
        pairs += len(roots)
    return triples, pairs


def between(a, b):
    z, h = data(a, b)
    w, g = data(1/a, b)
    sets = []
    for i, r in enumerate(z):
        rows = []
        base = (0, r*w[i], 1, 0) if i % 2 == 0 else (w[i]/r, 0, 0, 1)
        for k in ((1, 0, 0, 1), *klein(w[i], w[(i+1) % 4])):
            mat = mul(k, base)
            p, q, v, t = mat if i % 2 == 0 else mul(g, mul(mat, h))
            assert p*t != q*v
            rows.append((v, t, -p, -q))
        sets.append(rows)
    count = 0
    for three in combinations(sets, 3):
        for rows in product(*three):
            # The intersection of the three planes misses the Segre quadric.
            x, y, u, v = (det3([r[:j]+r[j+1:] for r in rows]) for j in range(4))
            assert x*v != y*u
            count += 1
    return count


def check():
    a, b = Fraction(3), Fraction(5)
    return self_test(a, b), self_test(1/a, b), between(a, b)


if __name__ == "__main__":
    print(check())
