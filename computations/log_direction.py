"""First face terms and the limit of the generator change at the origin."""
from sympy import Matrix, LeviCivita, diff, expand, prod, symbols

u, v, w, x, y, z = symbols("u v w x y z")
positions = (u, v, w, -u-v-w)
forms = (x, y, z, -x-y-z)


def log_matrix(a):
    def entry(i, j):
        if i == j:
            return 0
        k, l = sorted(set(range(4))-{i, j})
        return LeviCivita(i, j, k, l)*(a[k]-a[l])/4
    return Matrix(4, 4, entry)


def faces(p):
    result = []
    for i in range(4):
        j, k, l = sorted(set(range(4))-{i})
        result.append(expand((-1)**i*(p[j, k]+p[k, l]+p[l, j])))
    return tuple(result)


def flow(a):
    p = log_matrix(a)
    return Matrix([expand(-forms[j]*sum(p[i, j]*forms[i] for i in range(4)))
                   for j in range(3)])


def residual(a):
    r = Matrix([x, y, z])
    delta = flow(a)
    omega = Matrix([sum(a[i]*diff(forms[i], k)*prod(forms[j] for j in range(4) if i != j)
                        for i in range(4)) for k in r])
    return (r.cross(delta)-omega).expand()


if __name__ == "__main__":
    p = log_matrix(positions)
    print("Four faces", faces(p))
    print("Row sums", p*Matrix.ones(4, 1))
    print("Divergence", expand(flow(positions).jacobian([x, y, z]).trace()))
    print("Contraction residual", residual(positions))
