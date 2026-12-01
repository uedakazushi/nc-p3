"""Three root rows, symbolically, for the two same-side choices."""
from itertools import combinations
from math import comb

import sympy as sp


x, y, z, u, v, k, b = sp.symbols("x y z u v k b")
coords = (x, y, z)
exponents = [(i, j, 4-i-j) for i in range(5) for j in range(5-i)]
mons = [x**i*y**j*z**l for i, j, l in exponents]
conditions = []
for i, j, a, m, n in [(1, 2, 1, 1, 1), (2, 0, 1, 2, 1), (0, 1, k, 2, 1)]:
    for deg in range(m):
        for r in range(deg+1):
            conditions.append([int(e[i] == r and e[j] == deg-r) for e in exponents])
    for deg in range(n):
        for r in range(n-deg):
            conditions.append([comb(e[i], r)*a**(e[i]-r)
                               if e[i]+e[j] == m+deg and e[i] >= r else 0
                               for e in exponents])
c1 = k*x*y-k*y*z+x*z
c2 = k*y*z+x*y-x*z
c3 = x*y-x*z-y*z
quartics = [y*z*c1/k, x*z**2*(x-k*y), x**2*y*z,
            y*(k*x**2*y-k*y*z**2+x*z**2)/k, x**3*(y-z)]
columns = sp.Matrix([[sp.Poly(g, *coords).coeff_monomial(e) for e in exponents]
                     for g in quartics]).T
assert sp.Matrix(conditions)*columns == sp.zeros(10, 5)
# These minors certify both asserted ranks at every k != 0.
assert sp.factor(sp.Matrix(conditions)[:, (0, 1, 2, 3, 4, 5, 6, 8, 12, 14)].det()) == k
assert sp.factor(columns[(2, 7, 9, 10, 12), :].det()) == -1
psi = (x*c2*c3, y*c1*c3, z*c1*c2)
d = b*(k+1)-k
P = d*psi[0]-b*k*psi[1]
P1 = k*psi[1]+psi[2]
ell = x-b*z
h = y-z


def coefficient(form, chart, order):
    return sp.factor(sp.Poly(form.subs(chart, simultaneous=True), u).nth(order))


def normalize(row):
    scale = sp.lcm([sp.denom(f) for f in row])
    polys = [sp.factor(sp.cancel(scale*f)) for f in row]
    common = sp.gcd_list(polys)
    return [sp.factor(sp.cancel(f/common)) for f in polys]


forms = [ell*P, h*P, ell*P1] + [x*h*g for g in quartics]
jets = []
for r in (0, 2, 3):
    chart = {x: 1, y: r*u, z: u}
    a = [coefficient(f, chart, 2) for f in forms]
    c = [coefficient(f, chart, 3) for f in forms]
    jets.append([sp.factor((n*a[0]-m*c[0])/a[0]**2) for m, n in zip(a, c)])
jets = sp.Matrix(jets)
first_row = normalize([sp.factor(w) for w in (jets[:, 1].cross(jets[:, 2]).T*jets)[:, 3:]])
points = [(b, b/(b+k), 1), (b*(b+1), b+1, b)]
ordinary_rows = [normalize([sp.factor(g.subs(dict(zip(coords, pt)), simultaneous=True))
                            for g in quartics]) for pt in points]
target_B = [-b*k, -d, k*d]
terminal_rows = []
for i, chart in [(1, {x: u, y: 1, z: u*(1+v*u)}),
                 (2, {x: u*(k+v*u), y: u, z: 1})]:
    a, c = [j for j in range(3) if j != i]
    opposite_line = psi[a]*target_B[c]-psi[c]*target_B[a]
    eta = sp.factor(sp.solve(coefficient(opposite_line, chart, 4), v)[0])
    terminal_rows.append(normalize([sp.factor(coefficient(g, chart, 3).subs(v, eta))
                                    for g in quartics]))
delta = b*(k+1)-2*k
for side, rows, minor in [("XX", ordinary_rows, 2*k**2*(k+1)*delta),
                          ("YY", terminal_rows, 2*k*(k+1)*delta*d**3)]:
    matrix = sp.Matrix([first_row]+rows)
    assert sp.factor(matrix[:, (0, 3, 4)].det()-minor) == 0
    harmonic = matrix.subs(b, 2*k/(k+1))
    assert all(sp.factor(harmonic[:, a].det()) == 0 for a in combinations(range(5), 3))
    assert sp.factor(harmonic[:2, (0, 1)].det()) != 0
    print(side, "minor =", sp.factor(minor), "harmonic rank two")
