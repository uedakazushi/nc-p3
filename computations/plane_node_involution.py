"""The graph of an involution quotient and a plane quartic with one node."""
import sympy as sp

a, b, X, Z, W = sp.symbols("a b X Z W")


def split(form):
    A, L, C = sp.S.Zero, sp.S.Zero, sp.S.Zero
    for (i, j), coeff in sp.Poly(form, a, b).terms():
        assert i+j == 6
        if i % 2:
            L += coeff*X**((i-1)//2)*Z**((j-1)//2)
        elif i:
            A += coeff*X**((i-2)//2)*Z**(j//2)
        else:
            C += coeff*Z**2
    return A, L, C


def branch(form):
    A, L, C = split(form)
    return sp.expand(L*L-4*(A+Z*W)*(C-X*W))


def norm_test(form):
    disc = sp.discriminant(branch(form), W)/16
    return sp.expand(disc.subs({X: a*a, Z: b*b})-form*form.subs(a, -a))


if __name__ == "__main__":
    form = a*b*sp.prod(a-i*b for i in range(1, 5))
    q = branch(form)
    print("quartic", q)
    print("six directions", sp.factor(sp.discriminant(q, W)/16))
    print("norm discrepancy", norm_test(form))
