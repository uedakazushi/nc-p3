"""Changes of presentation and the projective branch quartic of the Bell family."""
from sympy import Matrix, cancel, eye, kronecker_product, symbols, zeros

if __package__:
    from .bell_center import U, crossings, clean
    from .bell_quaternion import A, B, C, D, discriminant
else:
    from bell_center import U, crossings, clean
    from bell_quaternion import A, B, C, D, discriminant


def transport():
    """Check the two changes generating the unmarked parameter orbit."""
    swap = eye(4)
    swap.row_swap(1, 2)
    r = Matrix([[-1, 1], [0, 1]])
    normalize = kronecker_product(r, r)
    t = crossings()
    color = crossings(2-U)
    vertex = crossings(U/(U-1))
    for i in (0, 1):
        assert clean(color[i]-swap*t[i]*swap) == zeros(4)
        assert clean(vertex[1-i]-normalize*t[i]*normalize) == zeros(4)
    curve = discriminant()
    k = 1/(U-1)
    p = discriminant(2-U).xreplace({A: C, C: A, B: D, D: B})
    q = discriminant(k*U).xreplace({B: k*B, D: k*D})
    return cancel(p/curve), cancel(q/curve)


def join(double=False, u=U):
    """Restrict the homogeneous equation to a line joining two axis points."""
    x, y = symbols("x y")
    curve = discriminant(u, double)
    values = curve.xreplace({A: x*A, B: x*B, C: y*C, D: y*D})
    return cancel(values/curve)


if __name__ == "__main__":
    print("projective scale factors", transport())
    print("line restriction", join())
