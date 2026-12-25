"""Check the two stable four-point pencils at the cusps, before the label quotient."""
import sympy as sp

X, t, u, v, n = sp.symbols('X t u v n')
a, c, b, d = sp.symbols('a c b d')


def separate():
    return t*u*(X-a)*(X-c)+v*(X-t*b)*(X-t*d)


def mixed():
    return u*(X-a)*(X-t*b)+v*(X-c)*(X-t*d)


def mixed_cancellation():
    f = sp.Poly(mixed().subs({u: c, v: -a}), X)
    return [sp.factor(f.nth(i)/t**int(i < 2))
            for i in range(3)]


def branch_equation():
    g = sp.cancel(separate().subs({u: 1, v: t*n})/t)
    return sp.expand(sp.discriminant(g.subs(t, 0), X))


def component_table(m):
    # Both classes measured by an oriented cycle on the double cover.
    # The isogeny kills the half-cycle exactly in the mixed case.
    if m < 1:
        raise ValueError('positive thickness required')
    return {e: (2*e % (2*m) == 0, 2*e % m == 0) for e in range(m+1)}


def theta(N):
    # (exponent of Q apart from beta^2, sign under x -> -x)
    power = 1-N
    return power-1, (-1)**power


if __name__ == '__main__':
    print('mixed:', mixed_cancellation())
    print('branch:', sp.factor(branch_equation()))
    print('half-cycle:', [e for e, flags in component_table(10).items()
                           if flags == (False, True)])
    print('sign:', [theta(N) for N in (0, 1)])
