"""Complementary elliptic quotient and extension map at three nodes."""
import sympy as sp


t, h = sp.symbols("t h")


def quotient():
    x = t/(t-1)
    v_squared = x*(x-1)*(x*x+(h-2)*x+1)
    return sp.cancel(v_squared*(t-1)**4/h - t*(t*t-t+1/h))


def duplication(t, h):
    return (t*t-1/h)**2/(4*t*(t*t-t+1/h))


def duplication_check():
    f = t*(t*t-t+1/h)
    tangent = f.diff(t)**2/(4*f)+1-2*t
    return sp.cancel(tangent-duplication(t, h))


def invariant(z):
    return 256*(z-3)**3/(z-4)


def exceptional():
    return [sp.factor(sp.together(invariant(h)-j)) for j in (0, 1728)]


if __name__ == "__main__":
    print("complement, duplication", quotient(), duplication_check())
    print("exceptional invariants", exceptional())
    print("extension over origin", sp.factor(duplication(1, h)))
