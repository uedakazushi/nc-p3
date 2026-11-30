"""Exact checks of the divisibility syzygy and the exceptional double cover."""

from sympy import Matrix, factor, symbols


s, t, u, v, a, b, c, d = symbols("s t u v a b c d")
# Test the polynomial identities before division by the normal plane.
hb, hc = a*s+b*t+u, c*s+d*t+v
col_b, col_c = u*hb, u*hc
assert (hc*col_b-hb*col_c).expand() == 0
# At a marked ribbon value the two polarized equations eliminate ell(A)
# even when w_q vanishes. At ell(A)=0 and A != 0 the q-pivot is nonzero.
wb, wc, wq, ell_a = symbols("wb wc wq ell_a")
eq_b, eq_c = wq*wb+ell_a*hb, wq*wc+ell_a*hc
assert (wb*eq_c-wc*eq_b-ell_a*(wb*hc-wc*hb)).expand() == 0

# In multiplication coordinates the three binary minors have no common
# projective root and the discriminant pulls back to the diagonal twice.
jet = Matrix([[s*u], [s*v+t*u], [t*v]])
minors = jet.diff(s).cross(jet.diff(t))
assert minors == Matrix([v**2, -u*v, u**2])
assert factor(jet[1]**2-4*jet[0]*jet[2]) == (s*v-t*u)**2
print("Plane syzygy, marked ribbon cancellation and exceptional branch conic verified")
