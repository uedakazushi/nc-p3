"""The symmetric cube of the three extension classes, with the vanishing divisor."""
import sympy as sp
from septic_three_line import auxiliary, cubic, d, v, x

Y = sp.Symbol("Y")


def ratio(x, d):
    return ((d-1)*x*x+2*x-1)**2, 4*d*x*(x-1)*(x*x+(d-2)*x+1)


def extension_form(d=d, v=v):
    num, den = ratio(x, d)
    return sp.resultant(cubic(x, d, v), num-Y*den, x)


def branch_data():
    b = auxiliary(d, v)
    return (sp.factor(sp.discriminant(b, v)),
            [sp.cancel(c/d**2) for c in sp.Poly(b, v).all_coeffs()])


if __name__ == "__main__":
    form = sp.Poly(extension_form(), Y, v)
    print("degrees", form.degree_list())
    print("at infinity", sp.factor(form.as_expr().coeff(v, 8)))
    print("leading Y coefficient", sp.factor(form.as_expr().coeff(Y, 3)))
    print("discriminant and normalized quartic", branch_data())
