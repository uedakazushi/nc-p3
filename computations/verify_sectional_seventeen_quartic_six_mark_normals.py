"""Verify binary Schur elimination and the leading term that separates a polar branch."""
from sympy import Matrix, diag, expand, symbols, zeros

s, z, t, b, c, f, g = symbols("s z t b c f g")
change = Matrix([[1, -b], [0, 1]])
initial = Matrix([[z, f+z*b], [f+z*b, g+z*c+2*b*f+z*b*b]])
reduced = change.T*initial*change
assert (reduced-Matrix([[z,f],[f,g+z*c]])).applyfunc(expand) == zeros(2)
incidence = (reduced*Matrix([1,t])).subs(z,-f*t).applyfunc(expand)
assert incidence[0] == 0
residual = f+g*t-c*f*t*t
assert expand(incidence[1]-residual) == 0
# On removal of the common power of s, the value and slope at p are f_0 and g_0.
f0, g0 = symbols("f0 g0")
jet = residual.subs({f:f0, g:g0})
assert jet.subs(t,0)==f0 and jet.diff(t).subs(t,0)==g0
# An actual family has a smooth branch even when the determinant has a double tangent.
example = residual.subs({f:s**3, g:s**2, c:1})
strict = (example/s**2).cancel()
assert strict.subs({s:0,t:0})==0 and strict.diff(t).subs({s:0,t:0})==1

# Schur correction when a rank-two block is inverted and the other block vanishes.
a, d, h = symbols("a d h", nonzero=True)
entries = symbols("u:4")
cross = h*Matrix(2,2,entries)
correction = cross.T*diag(1/a,1/d)*cross
assert correction.diff(h).subs(h,0)==zeros(2)
print("PASS: Schur first jet, exact incidence elimination, primitive residual and smooth branch")
