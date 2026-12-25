"""Two plane quadrics over each line bundle for a three-node gluing."""
import sympy as sp

x, y, a, j, r, k, A, B, C, g = sp.symbols("x y a j R k A B C g")


def generic():
    h = A+B*r+C*x
    moved = A+B/r+C/x
    u, v, w = 1+x*r*r, x+r*r, (1+x)*r
    p = A*A+C*C/j**2
    q = B*B+2*A*C+(1/j**2-1)*C*C
    s = 2*(A+C)*B+2*k*C*C/j
    relation = x*r**2/j**2-r**2+2*k*x*r/j+x/j**2-x**2
    residual = h**2+x*r*r*moved**2-p*u-q*v-s*w
    return sp.cancel(residual+C*C*(1+1/x)*relation)


def special():
    f = x*(x*x+a*x+1)
    u, v = y/x, -y/x
    h, moved = A+B*x+C*u, A+B/x+C*v
    expr = ((B**2+C**2)*(x**2+1/x)+(A*A+2*A*B+(a+1)*C*C)*(1+x)
            +2*C*(A-B)*(1-x)*u)
    first = sp.expand(h*h+x*moved*moved-expr).subs(y**2, f)
    h, moved = A+B*x+C*y, A+B/x-C*y/x**2
    expr = ((A**2+C**2)*(1+x**3)+(B*B+2*A*B+(a+1)*C*C)*(x+x*x)
            +2*C*(A-B)*(1-x)*y)
    second = sp.expand(h*h+x**3*moved*moved-expr).subs(y**2, f)
    return sp.cancel(first), sp.cancel(second)


def discriminants():
    cubic = x*(x-1+g)**2+x**2+(g*g-2)*x+1
    d = sp.factor(sp.discriminant(cubic, x))
    return d, sp.factor(sp.gcd(d, d.subs(g, -g)))


if __name__ == "__main__":
    print("residuals", generic(), special())
    print("discriminant, common divisor", discriminants())
