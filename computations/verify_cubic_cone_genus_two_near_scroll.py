#!/usr/bin/env python3
"""Exact identities for the aligned near-pair cubic-scroll boundary.

2026-12-02 / v1. Run from the repository root:
    python computations/verify_cubic_cone_genus_two_near_scroll.py

The parameter r remains indeterminate. This verifies the explicit scroll and
surface equations and the local elimination at the vertex, not the geometric
projection argument or a formal proof of cohomology.
"""

from __future__ import annotations

import json

import sympy as sp

from verify_cubic_cone_genus_two_nodal_models import zero


def main():
    r = sp.symbols("r", nonzero=True)
    w, j = r**-2, r+r**-2
    s, t, q, p, z = sp.symbols("s t q p z")
    A, B, C, L, P, D = sp.symbols("A B C L P D")
    coordinates = (A, B, C, L, P, D)
    scroll = (q*s*s, q*s*t, p*s, q*t*t, p*t, z)
    substitution = dict(zip(coordinates, scroll))
    minors = [A*L-B*B, B*C-A*P, B*P-L*C]
    zero(*(a.subs(substitution, simultaneous=True) for a in minors))

    delta = q*z*t*(p*t+w*z)-p*(p*t+j*z)**2
    G = L*D*(P+w*D)-P*(P+j*D)**2
    K = B*D*(P+w*D)-C*(P+j*D)**2
    zero(G.subs(substitution, simultaneous=True)-t*delta,
         K.subs(substitution, simultaneous=True)-s*delta)
    # Absolute primitivity of the expression linear in q.
    coefficient = sp.Poly(z*t*(p*t+w*z), p, t, z, domain=sp.QQ.frac_field(r))
    constant = sp.Poly(p*(p*t+j*z)**2, p, t, z, domain=sp.QQ.frac_field(r))
    assert sp.gcd(coefficient, constant).total_degree() == 0

    # Match every coordinate with the descended six sections; tau is the old
    # nodal direction parameter, whereas [s:t] is the scroll base.
    tau, U, V = sp.symbols("tau U V")
    n, m = tau+r, tau-w
    h = n*m
    pullback = {s: U, t: h*V, q: n, p: tau*m*V, z: tau*h*V*V}
    expected = [n*U*U, n*h*U*V, tau*m*U*V,
                n*h*h*V*V, tau*m*h*V*V, tau*h*V*V]
    zero(*(a.subs(pullback, simultaneous=True)-b for a, b in zip(scroll, expected)),
         delta.subs(pullback, simultaneous=True))

    E, F = sp.symbols("E F")
    old = {P: E-w*D, L: F+(2*r-w)*E+(r*r-2/r)*D}
    zero(G.subs(old, simultaneous=True)-(D**3+D*E*F-E**3))

    # The vertex belongs to X. The cubic equations eliminate P and C there;
    # the only remaining local equation is A*L-B^2.
    vertex = {A: 0, B: 0, C: 0, L: 0, P: 0, D: 1}
    zero(G.subs(vertex), K.subs(vertex), *(a.subs(vertex) for a in minors))
    jacobian = sp.Matrix([G, K]).jacobian([P, C]).subs(vertex)
    zero(jacobian.det()-j**4)
    zero(A*G-B*K-((A*L-B*B)*D*(P+w*D)-(A*P-B*C)*(P+j*D)**2),
         P*K-C*G-(B*P-L*C)*D*(P+w*D))
    local_G = G.subs(D, 1)
    local_K = K.subs(D, 1)
    zero(local_G.subs(P, 0)-w*L,
         local_K.subs({P: 0, B: 0})+j*j*C)

    # Divisor weight and intersection arithmetic, with H^3=3,H^2 R=1.
    assert 3*3-1 == 8
    # At the contracted section q=p=0, delta vanishes but its p derivative is
    # nonzero in the z=1 chart, consistently with the smooth resolution curve.
    zero(delta.subs({q: 0, p: 0}),
         sp.diff(delta, p).subs({q: 0, p: 0, z: 1})+j*j)

    print(json.dumps({
        "status": "PASS",
        "parameter": "r != 0, r^3 != -1; actual near-pair windows also require r^3 != 1",
        "scroll": "P(O + O(1) + O(2)) -> cone over S(1,2)",
        "surface_class": "3H-R, degree 8",
        "cubic_identities": ["G=t*delta", "K=s*delta"],
        "vertex_elimination_minor": "(r+r^(-2))^4",
        "vertex_local_equation": "A*L-B^2",
        "scope": "exact equations for the manuscript's all-projection exclusion; no formal proof or AS example"
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
