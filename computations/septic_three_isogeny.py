"""The cyclic order-four isogeny attached to gluing three nodes."""
import sympy as sp


def deck(point):
    j, u, v = point
    return -j, v, -u


def degree_four():
    j, e = sp.symbols("j e")
    a = -e**2-2
    first = j*j+e*j-1
    second = j*j-e*j-1
    return (sp.expand(first*second-(j**4+a*j**2+1)),
            sp.discriminant(first, j), sp.resultant(first, second, j))


def dual():
    x, a = sp.symbols("x a")
    f = x*(x*x+a*x+1)
    m_num = 3*x*x+2*a*x+1
    j_num = x*x-1
    j_squared = j_num*j_num/(4*f)
    eta = x-m_num*j_num/(4*f)
    return (sp.cancel(m_num*m_num/(4*f)-a-2*x-j_squared),
            sp.cancel(m_num*x-2*f-x*j_num),
            sp.cancel(eta*eta-j_squared**2-a*j_squared-1),
            sp.cancel(eta.subs(x, 1)))


def rational_conic():
    h, v = sp.symbols("h v")
    s = h*(1-2*v)/(h*v*v-1)
    p = 1+v*s
    return sp.cancel(p*p-1-s-s*s/h)


if __name__ == "__main__":
    print("quartic and branch pairs", degree_four())
    print("duplication, quartic and kernel", dual())
    print("rational quotient", rational_conic())
