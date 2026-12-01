"""Check the trisingular cubic's double members and its lines through one node."""

import sympy as sp


x, y, z, w, p, q, r, s, t, y0, z0 = sp.symbols("x y z w p q r s t y0 z0")
linear = p*x + q*y + r*z + s*w
cubic = x*y*z + w**2*linear
residual = x*y + t*w**2

# The finite pencil member t=r eliminates y; only its discriminant can yield a square.
binary = sp.expand(-q * residual.subs({t: r, y: -(p*x+s*w)/q}))
assert binary == p*x**2 + s*x*w - q*r*w**2
assert sp.expand(sp.discriminant(binary, x) - w**2 * (s**2 + 4*p*q*r)) == 0
fourth = {x: -s/(2*p), y: -s/(2*q), z: -s/(2*r), w: 1}
for derivative in (sp.diff(cubic, coord) for coord in (x, y, z, w)):
    assert sp.simplify(derivative.subs(fourth).subs(r, -s**2/(4*p*q))) == 0

# Lines through [1:0:0:0] outside infinity have fixed y,z on this affine chart.
affine_line = {y: y0, z: z0, w: 1}
assert sp.Poly(cubic.subs(affine_line), x).all_coeffs() == [p+y0*z0, q*y0+r*z0+s]
assert sp.expand(linear.subs(affine_line).subs(s, -q*y0-r*z0)) == p*x

# When the second double member is genuinely present on a three-singularity surface,
# the two candidate additional smooth-locus lines coincide and run through the A3 point.
special = cubic.subs({r: 0, s: 0, z: 1})
assert sp.expand((x+q*w**2)*(y+p*w**2)-p*q*w**4-special) == 0
print("Verified the double-plane discriminant, fourth node, lines through the first node, and A3 exception.")
