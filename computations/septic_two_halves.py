"""The Kummer pencil quotient, with homogeneous coordinates over a prime field."""


def bracket(v, w):
    return v[0]*w[1] - v[1]*w[0]


def affine(v, p):
    a, b = (i % p for i in v)
    if not b:
        if not a:
            raise ValueError("zero vector")
        return None
    return a*pow(b, -1, p) % p


def ratio(points, p):
    v, w, y, z = points
    return affine((bracket(v, y)*bracket(w, z), bracket(v, z)*bracket(w, y)), p)


def orbit(lam, v):
    """Translations for a marked quadruple (infinity, 0, 1, lam)."""
    x, y = v
    return (x, y), (lam*y, x), (x-lam*y, x-y), (lam*(x-y), x-lam*y)


def quotient(points, v, p):
    """Use the ordered images of the four branch values to identify K."""
    if len({affine(pt, p) for pt in points}) != 4:
        raise ValueError("the four images must be distinct")
    a, b, c, _ = points
    w = bracket(v, b)*bracket(c, a), bracket(v, a)*bracket(c, b)
    return ratio(orbit(ratio(points, p), w), p)


if __name__ == "__main__":
    p = 101
    marks = orbit(8, (1, 0))
    print("orbit quotient", [quotient(marks, v, p) for v in orbit(8, (17, 1))])
    print("branch orbit", ratio(marks, p))
