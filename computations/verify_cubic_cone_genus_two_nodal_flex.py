#!/usr/bin/env python3
"""Exact identities for the nodal flex models; geometry is proved in the text.

The only parameter relation used by ``check`` is r**3 + 1 == 0.  In particular
mu is not specialized to a numerical sample, and the non-Segre jet delta is
retained in the mu == 1 branch.
"""

from sympy import Matrix, Poly, QQ, cancel, diff, expand, fraction, groebner, limit, oo, rem, symbols

r, mu, t, u, delta = symbols("r mu t u delta", nonzero=True)
v = -mu * r
j = -r / mu
n = t - v
k = t - j
s = t**2 + r**2
count = 0


def check(name, expression):
    global count
    numerator, _ = fraction(cancel(expression))
    residue = rem(expand(numerator), r**3 + 1, r)
    assert cancel(residue) == 0, (name, cancel(residue))
    count += 1
    print("PASS", name)


def descent(name, polynomial, degree, ratio):
    poly = Poly(expand(polynomial), t)
    check(name, poly.nth(0) - ratio * poly.nth(degree))


check("jet normalization determinant", -(v**2 + 1/r) + r**2*(mu**2-1))
check("two torsion jet image", (2*v - (v**2-1/r)/v).subs(mu, 1))
check("root product", v*j-r**2)
check("root cubic product", v*j**2-1/mu)

eta, rho, sigma, scale, q0, q1 = symbols("eta rho sigma scale q0 q1")
local_z = rho*eta**2 + sigma*eta**3
q_local = q0 + q1*local_z
eta_new = eta/(scale + q_local*eta)
check("corner third centre transformation", limit(local_z/eta_new**2, eta, 0)-scale**2*rho)
check("corner fourth centre transformation",
      limit((local_z/eta_new**2-scale**2*rho)/eta_new, eta, 0)
      -scale**3*sigma-2*scale**2*q0*rho)

# Coefficient triples (U^2, UV, V^2) of the complete fork system.
fork_coeffs = [
    (n, -t/v, delta*t*n/v),
    (0, n*t, 0),
    (0, n*s, 0),
    (0, 0, t*n**2),
    (0, 0, t**2*n**2),
    (0, 0, (1-mu*t**3)*n**2),
]
for i, (aa, bb, dd) in enumerate(fork_coeffs):
    descent(f"fork descent a {i}", aa, 1, mu*r)
    descent(f"fork descent b {i}", bb, 3, -mu)
    descent(f"fork descent d {i}", dd, 5, mu/r)
    scalar = Poly(aa, t).nth(1)
    check(f"fork centre conditions {i}", (bb.subs(t, v)+scalar) if hasattr(bb, "subs") else scalar)
    check(f"fork finite value {i}", dd.subs(t, v) if hasattr(dd, "subs") else dd)
    check(f"fork finite jet {i}", diff(dd, t).subs(t, v)-delta*scalar)

x, y, z0, p, q, h = [aa*u**2+bb*u+dd for aa, bb, dd in fork_coeffs]
check("fork inverse base", q/p-t)
check("fork inverse fibre", n*y/p-u)
check("fork complete p chart", n*t*x/p-n**2*(y/p)**2+(t/v)*(y/p)-delta*t/v)

X, Y, Z0, P0, Q0, H0 = symbols("X Y Z0 P0 Q0 H0")
LL = (j**2+2*v*j)*P0-(v+2*j)*Q0-H0/mu
PP = Q0-j*P0
ZZ = Z0-(v+j)*Y
a = -(mu**2-1)/(mu**3*r)
b = -1/(mu**3*r)
sub_fork = {X:x.subs(delta, 0), Y:y, Z0:z0, P0:p, Q0:q, H0:h}
check("fork residual L pullback", LL.subs(sub_fork)-n**3*k**2)
check("fork residual P pullback", PP.subs(sub_fork)-t*n**2*k)
check("fork residual Z pullback", ZZ.subs(sub_fork)-n**2*k*u)
check("fork first quadric", (X*LL-ZZ**2+a*Y*PP+b*ZZ*P0).subs(sub_fork))
check("fork second quadric", (ZZ*PP-Y*LL).subs(sub_fork))
check("direction cubic", p**3-mu*q**3-p*q*h)

lp, pp, pv = symbols("lp pp pv")
q_from = pp+j*pv
h_from = -mu*lp+mu*j*(v-j)*pv-mu*(v+2*j)*pp
direction = pv**3-mu*q_from**3-pv*q_from*h_from
check("direction cubic in residual coordinates",
      direction-mu*(pv*(pp+j*pv)*lp-pp**3+(v-j)*pv*pp**2))
check("triple plane leading coefficient", (v-j)*b-j*a)
xx, yy, zz = symbols("xx yy zz", nonzero=True)
loc_p = yy*zz*(zz-b*pv)/(xx*zz+a*yy**2)
loc_l = zz**2*(zz-b*pv)/(xx*zz+a*yy**2)
loc_cubic = mu*(pv*(loc_p+j*pv)*loc_l-loc_p**3+(v-j)*pv*loc_p**2)
for order in range(3):
    check(f"triple plane order {order}", diff(loc_cubic, zz, order).subs(zz, 0))

# The non-Segre two-torsion fork has three quadrics, with delta retained.
vf = -r
TT = Q0-vf*P0
RR = vf**2*P0-vf*Q0-H0
SS = RR-2*vf*TT
WW = Z0-2*vf*Y-P0/vf
fork_one = {X:x.subs(mu, 1),Y:y.subs(mu, 1),Z0:z0.subs(mu, 1),
            P0:p.subs(mu, 1),Q0:q.subs(mu, 1),H0:h.subs(mu, 1)}
torsion_quadrics = [
    X*TT-Y*WW-delta*P0**2/vf,
    X*SS-WW**2-P0*WW/vf-delta*vf*(TT**2-P0*SS),
    WW*TT+P0*TT/vf-Y*SS,
]
for i, form in enumerate(torsion_quadrics):
    check(f"non-Segre torsion quadric {i}", form.subs(fork_one))
st, tt, ww, xx, yy, pv = symbols("st tt ww xx yy pv")
eliminated_w = yy*st/tt-pv/vf
eliminated_x = (yy*eliminated_w+delta*pv**2/vf)/tt
q_middle = xx*st-ww**2-pv*ww/vf-delta*vf*(tt**2-pv*st)
check("torsion height-three elimination",
      tt*q_middle.subs({xx:eliminated_x,ww:eliminated_w})
      -(delta/vf)*(pv**2*st+vf**2*pv*tt*st-vf**2*tt**3))
check("torsion base cubic",
      vf**2*(pv**3-(tt+vf*pv)**3-pv*(tt+vf*pv)*(-3*vf*tt-st))
      -(pv**2*st+vf**2*pv*tt*st-vf**2*tt**3))

# Corner model: degree-four base and a third quadric for every allowed mu.
corner = [n*u**2-t/v, n**2*k*u, t*n, t**2*n, t**3*n, (t**4-r)*n]
ac, bc, cc, dc, ec, fc = corner
ell_poly = expand(n**2*k**2)
ell = Poly(ell_poly, t)
L_corner = fc+ell.nth(3)*ec+ell.nth(2)*dc+ell.nth(1)*cc
Q_corner = (cc*ec-(v+2*j)*cc*dc+(2*v*j+j**2)*cc**2
            -(v*j**2/r)*(dc*ec-cc*fc))/v
check("corner L constant", ell.nth(0)+r)
check("corner L pullback", L_corner-n**3*k**2)
check("corner base first quadric", cc*ec-dc**2)
check("corner base second quadric", dc*fc-ec**2+r*cc**2)
check("corner third quadric", ac*L_corner-bc**2+Q_corner)
check("corner base inverse", dc/cc-t)
check("corner fibre inverse", t*bc/(n*k*cc)-u)
check("corner open coordinate", bc/L_corner-u/(n*k))
check("corner global M frame descent", (n*k).subs(t, 0)+1/r)

zeta = symbols("zeta")
corner_t = v+eta**2*(1+eta*zeta)
weak_A = (corner_t-v-(corner_t/v)*eta**2)/eta**3
weak_C = corner_t*(corner_t-v)*eta**2/eta**3
check("corner fourth-centre A", weak_A-zeta+eta/v+eta**2*zeta/v)
check("corner fourth-centre C first jet", diff(weak_C, eta).subs(eta, 0)-v)

# The new pencil and the four-generator reflexive module are independent of
# the particular nodal parametrization once a != 0.
aa = symbols("a", nonzero=True)
A,B,C,D,E,F = symbols("A B C D E F")
f1 = B*D-A*C
f2 = aa*A*B+C*E+D*F
gb = groebner([f1,f2],A,B,C,D,E,F,domain=QQ.frac_field(aa))
G = A*F/B
relations = [
    (C,-A,0,0),(D,0,-A,0),(0,D,-C,0),(-C,0,B,0),
    (-F,0,0,B),(0,0,-F,C),(aa*A,0,E,D),(aa*B,E,0,C),
]
for i, row in enumerate(relations):
    expression = sum(c0*g0 for c0,g0 in zip(row,(A,C,D,G)))
    numerator,_ = fraction(cancel(expression))
    residue = gb.reduce(expand(numerator))[1]
    check(f"third-pencil residual relation {i}", residue)
mat = Matrix([
    [0,1,-1,0,0,0,0,0], [0,0,0,0,-1,0,0,0],
    [0,0,0,0,0,-1,0,0], [0,-1,0,0,1,0,0,0],
    [0,0,0,0,0,0,1,0], [0,0,0,0,0,0,0,1],
    [aa,0,0,0,0,1,0,0], [aa,0,0,1,0,0,0,1],
])
assert cancel(mat.det()/aa) in (1,-1)
count += 1
print("PASS eight-product coefficient determinant =", mat.det())
alpha,beta = symbols("alpha beta")
hess = Matrix([[diff(alpha*f2+beta*f1,vi,vj)/2 for vj in (A,B,C,D,E,F)]
               for vi in (A,B,C,D,E,F)])
check("third-pencil determinant", hess.det()+aa**2*alpha**6/64)
check("third-pencil cancellation on other plane",
      gb.reduce(expand(fraction(cancel(G+E+aa*A**2/D))[0]))[1])

# Node charts and the fork's final vertex exceptional.
node_coeffs = [n*(1-mu*t**3)/s**2,-t/(v*n*s),delta*t/(v*n*(1-mu*t**3))]
for i,(coef,value) in enumerate(zip(node_coeffs,(-mu,0,0))):
    check(f"node coefficient finite {i}", limit(coef,t,0)-value)
    check(f"node coefficient infinity {i}", limit(coef,t,oo)-value)
fork_t = v+eta*(1+eta*zeta)
ratio_x = cancel((x/y).subs({t:fork_t,u:1/eta}))
ratio_z = cancel((z0/y).subs(t,fork_t))
check("fork exceptional coordinate derivative", diff(limit(ratio_x,eta,0),zeta)-1/v)
check("fork exceptional transverse derivative", diff(ratio_z,eta).subs(eta,0)-(1-mu**-2))

print(f"Verified {count} exact identities over Q(r,mu) with r^3=-1; no AS existence claim.")
