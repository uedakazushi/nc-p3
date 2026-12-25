"""Two exceptional Kummer pairs in the sharpness proof for rank two."""
import sympy as sp


def graph_check():
    u, v, a, x, r, c = sp.symbols("u v a x r c")
    f = 1 + u**2*v**2 - x*(u**2+v**2) + c*u*v
    c2 = 4*(1+x**2-r*x)
    disc = sp.discriminant(f, v)
    assert sp.expand(disc.subs(c**2, c2)-4*x*(u**4-r*u**2+1)) == 0
    section = sp.expand(f.subs(v, sp.I*u)).subs(u**2, a)
    assert sp.expand(section-(1-a**2+sp.I*c*a)) == 0
    f1 = sp.resultant(section, c**2-c2, c)
    assert sp.expand(f1-((a*a+1)**2-4*x*(r-x)*a**2)) == 0
    assert sp.expand(f1-(a*a+1-r*a)*(a*a+1+r*a)
                     -(2*x-r)**2*a*a) == 0
    return sp.factor(f1)


def order_four():
    # J: y^2=x^3+x. (1,sqrt(2)) doubles to (0,0).
    y = sp.sqrt(2)
    slope = 4/(2*y)
    assert sp.simplify(slope**2-2) == 0
    assert sp.simplify(slope-y) == 0
    a = sp.I*(sp.sqrt(2)+1)
    assert sp.simplify(a-1/a-2*sp.I*sp.sqrt(2)) == 0
    assert sp.simplify((a+1/a)**2) == -4
    return a


def kernel_check(m):
    # Ell=(1,0), t=(0,m) in E[2m].
    n = 2*m
    ell = 1
    eta = (-2*ell) % n
    assert (m*ell) % n != 0 and m*eta % n == 0
    halves = {ell}
    if m % 2 == 0:
        halves.add((ell+m*ell) % n)
    signs = {min(a, n-a) for a in halves}
    return 2*len(signs)


if __name__ == "__main__":
    print(graph_check(), order_four())
    print([kernel_check(m) for m in range(2, 13)])
