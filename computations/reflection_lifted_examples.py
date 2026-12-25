"""Two commuting involutions on a primitive elliptic quartic pencil."""
from sympy import cancel, discriminant, factor, symbols

x, y, a, p, z = symbols("x y a p z")
cubic = x*(x-1)*(x-a)
pencil = a*(x-1)*(x-p)/(y*(p*x-a))
numerator = a**2*(x-1)*(x-p)**2
denominator = x*(x-a)*(p*x-a)**2


def translated():
    return pencil.subs({x: a/x, y: -a*y/x**2}, simultaneous=True)


def fixed_polynomial():
    return numerator + denominator


def exceptional():
    return factor(discriminant(fixed_polynomial(), x))


def target_maps():
    return [z, -z, 1/z, -1/z]


if __name__ == "__main__":
    print("product under translation",
          cancel((pencil*translated()).subs(y**2, cubic)))
    print("fixed points", factor(fixed_polynomial()))
    print("discriminant", exceptional())
