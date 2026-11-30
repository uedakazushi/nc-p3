"""Exact coefficient identities for the genus-two conductor ribbon and its polar block."""

from itertools import permutations

import sympy as sp


def equal(left, right):
    assert sp.expand(left - right) == 0


def forms(prefix, count):
    return sp.symbols(f"{prefix}0:{count}")


def binary(coeff, x, y):
    a, b, c = coeff
    return a*x*x + 2*b*x*y + c*y*y


def bilinear(coeff, x, y, a, b):
    return sum(k*v for k, v in zip(coeff, (x*a, x*b, y*a, y*b)))


s, t, u, v, l, m = sp.symbols("s t u v l m")
p, r, j = (forms(prefix, 3) for prefix in ("p", "r", "j"))
cross = forms("c", 4)
P = binary(p, u, v)
PA = binary(p, s, t)
polar = p[0]*u*s + p[1]*(u*t+v*s) + p[2]*v*t
B2 = binary(r, u, v)
C = bilinear(cross, s, t, u, v)
C2 = binary(j, u, v)
minor = P*(PA+C+C2) - (-polar+B2)**2
equal(P*PA-polar**2, (p[0]*p[2]-p[1]**2)*(u*t-v*s)**2)

segre = {s: l*s, t: l*t, u: m*s, v: m*t}
b = binary(r, s, t)
equal(minor.subs(segre, simultaneous=True),
      m**3*(l*PA*(bilinear(cross, s, t, s, t)+2*b)
            + m*(PA*binary(j, s, t)-b*b)))

# Keep t in C: only the direction pair changes to (s,0) for the plane.
plane = p[0]*u**2*(p[0]*s**2+C.subs(v, 0)+j[0]*u**2) - (-p[0]*u*s+r[0]*u**2)**2
equal(plane, u**3*(p[0]*(bilinear(cross, s, t, 1, 0)+2*s*r[0])
                   + u*(p[0]*j[0]-r[0]**2)))

V, W, T, J, a, d = sp.symbols("V W T J a d")
col_p = m*(l*V+m*W)
col_q = -l*l*V+l*m*T+m*m*J
equal((l*a-m*d)*col_p+m*a*col_q,
      m**2*(l*(a*(W+T)-d*V)+m*(a*J-d*W)))
equal((a*s-d*u)*u*(V+u*W)+a*u*(-s*V+u*T+u*u*J),
      u**2*(a*s*W-d*V+a*T+u*(a*J-d*W)))

# Two input roots on the same projection. Test the first coefficient of the
# divided difference before imposing the polar identity on the mixed block.
h, x, y, dx, dy, g, n = sp.symbols("h x y dx dy g n")
centre = {u: x*h, v: y*h}
directional = sp.diff(P, u)*dx + sp.diff(P, v)*dy
mixed = 2*h*(g*dx+n*dy)
equal(sp.expand(directional.subs(centre)+mixed).coeff(h, 1),
      2*((p[0]*x+p[1]*y+g)*dx+(p[1]*x+p[2]*y+n)*dy))
# A determinant-one shear exposes the orders of all three symmetric blocks.
w = sp.symbols("w")
A1, A2 = sp.symbols("A1 A2")
shear = {u: u+w*A1, v: v+w*A2}
after = P + (2*w*B2+w**2*(C+C2)).subs(shear, simultaneous=True)
longitudinal = sp.expand(after.subs({u: 0, v: 0}))
equal(longitudinal, w**3*(bilinear(cross, s, t, A1, A2)+2*binary(r, A1, A2))
      + w**4*binary(j, A1, A2))
for coord in (u, v):
    mixed_row = sp.expand(after.diff(coord).subs({u: 0, v: 0}))
    assert all(mixed_row.coeff(w, i) == 0 for i in (0, 1))

orders = ((3, 2), (2, 0))
for perm in permutations(range(4)):
    order = sum(orders[i//2][col//2] for i, col in enumerate(perm))
    crosses = any(i//2 != col//2 for i, col in enumerate(perm))
    assert order >= (7 if crosses else 6)
print("PASS: full normal polar, two ribbon minors, row factors and tangent discriminant orders")
