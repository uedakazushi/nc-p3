"""Check four quartic pencils and coprimality of their polar curves at one base."""
from itertools import product
from math import comb

import sympy as sp


x, y, z, u = sp.symbols("x y z u")
coords = (x, y, z)
base = (57, 53, 53)
k = -3
c1 = k*x*y-k*y*z+x*z
c2 = k*y*z+x*y-x*z
c3 = x*y-x*z-y*z
psi = (x*c2*c3, y*c1*c3, z*c1*c2)
line = y-z
line0 = -53*x+y+56*z
opposite0 = 5*psi[0]-5*psi[1]+8*psi[2]
opposite1 = -5*psi[0]-19*psi[1]
product0 = line0*opposite0
products = [product0, line*opposite0, line0*opposite1]


def value(form, point):
    return form.subs(dict(zip(coords, point)))


def primitive(form):
    return sp.Poly(form, *coords).clear_denoms(convert=True)[1].primitive()[1].as_expr()


def coefficient(form, chart, order):
    return sp.Poly(form.subs(chart, simultaneous=True), u).nth(order)


def polar(form):
    return sum(v*form.diff(var) for v, var in zip(base, coords))


def wronskian(a, b):
    return sp.expand(a*polar(b)-b*polar(a))


# Quartic flags (1,1), (2,1), (2,1) in the first plane.
exponents = [(i, j, 4-i-j) for i in range(5) for j in range(5-i)]
mons = [x**i*y**j*z**l for i, j, l in exponents]
flag = []
for i, j, slope, mult, near in [(1, 2, 1, 1, 1), (2, 0, 1, 2, 1), (0, 1, k, 2, 1)]:
    for d in range(mult):
        for r in range(d+1):
            flag.append([int(e[i] == r and e[j] == d-r) for e in exponents])
    for d in range(near):
        for r in range(near-d):
            flag.append([comb(e[i], r)*slope**(e[i]-r)
                         if e[i]+e[j] == mult+d and e[i] >= r else 0 for e in exponents])
quartics = [primitive(sum(c*m for c, m in zip(vec, mons))) for vec in sp.Matrix(flag).nullspace()]
assert len(quartics) == 5
forms = products + [x*line*g for g in quartics]
jets = []
for direction in (0, 2, 3):
    chart = {x: 1, y: direction*u, z: u}
    a = [coefficient(f, chart, 2) for f in forms]
    b = [coefficient(f, chart, 3) for f in forms]
    jets.append([(w*a[0]-v*b[0])/a[0]**2 for v, w in zip(a, b)])
jet_matrix = sp.Matrix(jets)
assert jet_matrix[:, 1:3].rank() == 2
first_row = list((jet_matrix[:, 1].cross(jet_matrix[:, 2]).T*jet_matrix)[:, 3:])

# X_i are ordinary plane points, Y_i use the second infinitesimal chart.
points = [(sp.Rational(57, 53), -sp.Rational(57, 102), 1),
          (sp.Rational(110, 53), sp.Rational(110, 57), 1)]
charts = [{x: u, y: 1, z: u*(1-sp.Rational(2, 21)*u)},
          {x: u*(k-sp.Rational(108, 17)*u), y: u, z: 1}]
rows = {}
for i in range(2):
    rows[i, "X"] = [value(f, points[i]) for f in forms[3:]]
    rows[i, "Y"] = [coefficient(f, charts[i], 4) for f in forms[3:]]
    assert value(product0, points[i]) and coefficient(product0, charts[i], 4)

contact = primitive(sp.cancel(wronskian(opposite0, opposite1)/(line*c1)))
assert sp.Poly(contact, *coords).total_degree() == 6
for i, j in product("XY", repeat=2):
    tests = sp.Matrix([first_row, rows[0, i], rows[1, j]])
    assert tests.rank() == 3
    pencil = [primitive(sum(a*g for a, g in zip(v, quartics))) for v in tests.nullspace()]
    jac = primitive(wronskian(*pencil))
    assert sp.Poly(jac, *coords).total_degree() == 7
    assert sp.gcd(contact, jac) == 1
    print(i+j, "root test rank 3, coprime sextic and septic")
