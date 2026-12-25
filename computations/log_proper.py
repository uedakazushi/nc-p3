"""Simultaneous blowups, the signed action and the marked nodal cubic."""
from itertools import permutations
from sympy import cancel, factor, symbols

e, u, z, p, q = symbols("e u theta p q")


def chart(a=e, b=u, c=z):
    h = 1+c
    return (-a*(1-b*h), a*(1+b*h), -2*a*b, -2*a*b*c)


def recover(r):
    x, y, c, d = r
    return tuple(map(cancel, ((y-x)/2, c/(x-y), d/c)))


def central(x=p, y=q):
    return (1-x/2, -1-x/2, (x+y)/2, (x-y)/2)


def squares():
    a = central()
    return tuple(factor((a[0]+b)**2) for b in a[1:])


def stabilizer():
    zero = central(0*p, 0*q)
    for order in permutations(range(4)):
        b = [zero[i] for i in order]
        if b[0] and b[2] == b[3] == 0:
            r = [central()[i]/b[0] for i in order]
            yield order, (factor(r[2]+r[3]), factor(r[2]-r[3]))


def exceptional(a, b):
    return (a+b)**2, (a-b)**2


def branch():
    a, b, c = squares()
    return tuple(map(factor, (
        (a+b+c)**2-4*(a*b+b*c+c*a),
        (a-b)**2*(b-c)**2*(c-a)**2,
        a*b*c,
    )))


if __name__ == "__main__":
    print("Coordinates", recover(chart()))
    print("Central stabilizer", list(stabilizer()))
    print("Three branch values", squares())
    print("Fixed line, discriminant, two-torsion", branch())
