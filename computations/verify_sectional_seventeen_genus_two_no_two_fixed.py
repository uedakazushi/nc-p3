"""Exact local vertex and special-fibre calculations in the two-fixed case."""
import sympy as sp

r, s, t, U, V, W, l, m, n = sp.symbols("r s t U V W l m n")
coordinates = {U: r*s*s, V: r*s*t, W: r*t*t}
assert (U*W-V*V).subs(coordinates).expand() == 0
directions = [(expr.subs(coordinates)/r).expand() for expr in (U, V, l*U+m*V+n*W)]
assert [expr.subs(s, 0) for expr in directions] == [0, 0, n*t*t]
assert sp.groebner([expr.subs({t: 1, n: 0}) for expr in directions], s, l, m).polys[0].as_expr() == s
a, c, z = sp.symbols("a c z", nonzero=True)
B = sp.Symbol("B")
special_fibre = c*W**2 + B*W + a*z
assert sp.diff(special_fibre, z) == a
assert special_fibre.subs({z: 0, W: -B/c}) == 0
assert sp.diff(special_fibre, W).subs(W, -B/c) == -B
# A binary quadratic with two distinct zeros cannot be the constant term
# of a doubled line with monic leading coefficient.
x, y, k, j = sp.symbols("x y k j")
assert sp.discriminant(x*(x-y), x) == y*y
assert sp.discriminant((k*x+j*y)**2, x) == 0
print("PASS: residual centre on the special fibre and reduced two-root conic")
