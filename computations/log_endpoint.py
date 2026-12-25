"""The planar triple limit and the finite endpoint chart of the second quotient."""
from sympy import Matrix, cancel, factor, prod, symbols

x, y, z, s, u, v, d = symbols("x y z s u v d")


def plane():
    X = Matrix([x, y, z])
    R = z/x-y**2/(2*x**2)
    a = x**3*z*(Matrix([1/x, 0, -1/z])+Matrix([R]).jacobian(X).T)
    return a.applyfunc(cancel)


def values():
    return [plane().subs(point).applyfunc(lambda f: f.expand().coeff(var, j))
            for point, var, n in [({y: 1, z: 0}, x, 3), ({x: y**2, z: 1}, y, 3),
                                   ({x: 1, y: 0, z: 1}, x, 1)]
            for j in range(n)]


def chart():
    a = (u, v, -u-v)
    f = [(1-a[(i+1) % 3]*a[(i+2) % 3]/3) for i in range(3)]
    r = [s*b*c for b, c in zip(a, f)]+[s*prod(a)]
    return r, prod(f), [b*c for b, c in zip(a, f)]


def endpoint():
    a = (u, v, -(u+v)/(1+u*v))
    r = [d*b for b in a]+[d*prod(a)]
    M = prod(r[:3])
    return cancel(sum(r)), cancel(M/r[3]), [
        cancel(r[i]*r[j]*r[3]/M-a[i]*a[j])
        for i in range(3) for j in range(3)]


if __name__ == "__main__":
    print("Plane", plane())
    print("Two triple points and a simple point", all(g.is_zero_matrix for g in values()))
    print("Product divided by simple value", factor(prod(chart()[0][:3])/chart()[0][3]))
    print("Even chart", endpoint())
