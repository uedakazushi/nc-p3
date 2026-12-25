"""The elliptic quotients as four lines of a pencil in the affine-configuration plane."""
from fractions import Fraction
from plane_node_mixed import AFFINE, solutions, j4


def plane(v):
    return tuple(i-v[-1] for i in v[:3])


FRAME = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]


def det(p, q, r):
    x, y, z = p
    a, b, c = q
    d, e, f = r
    return x*(b*f-c*e)-y*(a*f-c*d)+z*(a*e-b*d)


def pencil_j(center, v):
    a, b, c, d = v
    x = Fraction(det(center, a, c)*det(center, b, d),
                 det(center, a, d)*det(center, b, c))
    return 256*(1-x+x*x)**3/(x*x*(1-x)**2)


def verify():
    a = plane(AFFINE)
    counts = []
    for z, (_, points, _) in solutions():
        b = plane([Fraction(1, y-z[4]) for y in z[:4]])
        for i in range(4):
            value = pencil_j(a, FRAME[:i]+FRAME[i+1:]+[b])
            assert value == j4(points[:i]+points[i+1:])
            counts.append(value)
    return len(counts), len(set(counts))


if __name__ == "__main__":
    print("pencils compared, distinct elliptic quotients", verify())
