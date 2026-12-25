"""Split extensions and an actual collision of marked semiabelian Pryms."""
import sympy as sp
from septic_three_line import auxiliary, cubic, double_points, x
from septic_three_torelli import Y, extension_form

p = sp.Symbol("p")


def marked_pair(p):
    return -p**4/(2*(2-p*p)), 2*(p-1)/p**2


def repeated(p):
    return -(p**3-p-2)**2/(4*p**3*(p*p-1))


def verify():
    d, v = marked_pair(p)
    l = 2/(2-p*p)
    t = 1-1/p
    return (sp.cancel(auxiliary(d, v)),
            sp.cancel(cubic(x, d, v)-(x-l)*(x-1+p)**2),
            sp.cancel((t*t-1/d)**2/(4*t*(t*t-t+1/d))-repeated(p)))


def example(p):
    d, v = map(sp.expand, marked_pair(p))
    poly = sp.Poly(extension_form(d, v), Y, extension=sp.I)
    return d, v, sp.expand(double_points(d, v)), poly.monic().as_expr()


if __name__ == "__main__":
    print("residuals", verify())
    for point in (sp.I, -sp.I):
        print("d, v, admissibility and affine extension divisor", example(point))
