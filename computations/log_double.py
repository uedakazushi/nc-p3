"""A double member of the logarithmic arrangement and two successive directions."""
from sympy import Matrix, cancel, expand, factor, prod, symbols

x, y, z, t, s, d, m, n = symbols("x y z t s d m n")
X = Matrix([x, y, z, t])


def forms():
    h = y+z+d*t
    return Matrix([x+s*h, x-s*h, y, z])


def residues(mu=m, nu=n):
    return Matrix([(-mu-nu+1/s)/2, (-mu-nu-1/s)/2, mu, nu])


def directions():
    r = forms().jacobian(X).det()*residues()
    return tuple(map(factor, (r[1]-r[0], r[2]/(r[0]-r[1]), r[3]/(r[0]-r[1]))))


def plane(mu=m, nu=n):
    return Matrix([y*z*((-mu-nu)*x-y-z), x*z*(mu*x+y), x*y*(nu*x+z)])


def specialization():
    f = forms()
    a = prod(f)*f.jacobian(X).T*Matrix([r/g for r, g in zip(residues(), f)])
    return a.applyfunc(cancel).subs({s: 0, d: 0})


def scheme():
    f = plane()
    # At the two length-two points, include the tangent in the x direction.
    points = [(0, 0, 1), (0, 1, 0), (0, 1, -1), (1, 0, 0), (1, -m, -n)]
    return [g.subs(dict(zip((x, y, z), p))).applyfunc(expand)
            for g, pts in ((f, points), (f.diff(x), points[:2])) for p in pts]


def fixed():
    return (plane(0, n)-y*X[:3, :].cross(Matrix([0, n*x+z, -z]))).expand()


if __name__ == "__main__":
    print("Difference and ratios", directions())
    print("Plane limit", specialization())
    print("Values and tangents", all(g.is_zero_matrix for g in scheme()))
    print("Residual field check", fixed())
