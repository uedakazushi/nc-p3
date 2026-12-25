"""Cayley branch pencil, the difference of infinities and the moving points."""
from sympy import diff, expand, prod, symbols

a, b, c, t = symbols("a b c t")
roots = (a, b, c, -a-b-c)


def constants():
    h = prod(a-q for q in roots[1:])
    d = [(a+q)**2 for q in roots[1:]]
    k = d[0]-(a-roots[2])*(a-roots[3])
    return h, k, d


def cubic():
    h, k, d = constants()
    return expand(prod((k-x)*(t-a)-h for x in d)+h**2*prod(t-q for q in roots[1:]))


def duplication():
    h, k, d = constants()
    g = prod(t-x for x in d)
    return (expand(g.subs(t, k)+h*h), expand(diff(g, t).subs(t, k)-4*a*h),
            expand(sum(d)-2*k-4*a*a))


def avoid():
    u, A, B = symbols("u A B")
    quad = expand(9*u**2-4*(3*u**2+A))
    singular = expand((4*A**3+27*B**2).subs(B, -u**3-A*u).subs(A, -3*u**2/4))
    return quad, singular


def direction():
    # Derivative of -v/u at q=p on the graph v=-u.
    recip = symbols("z:4")
    return tuple(x-sum(recip)/4 for x in recip)


if __name__ == "__main__":
    print("Quartic to cubic", cubic())
    print("Difference of infinities", duplication())
    print("Forbidden points and singular discriminant", avoid())
    print("Second graph", direction())
