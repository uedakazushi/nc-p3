"""Two double planes, the ordinary double point and incompatible specializations."""
from sympy import Matrix, cancel, factor, symbols

a, b, h, s, v, t, z = symbols("a b h s lambda t z")
p, m, n = symbols("p eta eta_prime")


def splitting():
    det = Matrix([[1, s, 0, 0], [1, -s, 0, 0],
                  [0, 0, 1, h], [0, 0, 1, -h]]).det()
    return tuple(cancel(det*r/2) for r in (v+a/s, v-a/s, -v+b/h, -v-b/h))


def uvw(r):
    x, y, q, f = r
    return tuple(map(factor, ((x-y)/4, (q-f)/4, (x+y)/4)))


def invariant(r):
    u, v1, w = uvw(r)
    return cancel(w/(u*v1))


def limits(i=m, j=n):
    x, y, q, f = 2*p, -2*p-4*p**2*i, -2*p-4*p**2*j, 2*p+4*p**2*(i+j)
    return tuple(invariant(r).subs(p, 0) for r in [(x, y, q, f), (x, q, y, f)])


def conifold():
    return Matrix([[t, z], [s*t, s*z]])


if __name__ == "__main__":
    print("Splitting", uvw(splitting()), invariant(splitting()))
    print("Two specializations", limits())
    print("Ordinary double point", conifold().det())
