"""Exact identities for the common node/cusp product-surface model.

These checks verify coordinate and jet formulas. The complete cluster
classification, effectiveness, and pushforward cycle statements are proved
in joint_common_cycle_and_product_model.tex.
"""

import sympy as sp

s, t, U, V, u, v, r = sp.symbols("s t U V u v r")
a, b, c, A, B, C = sp.symbols("a b c A B C")
z, xi, y, w = sp.symbols("z xi y w")
d0 = sp.symbols("d0", nonzero=True)
d1 = sp.symbols("d1")
a0, a1, b0, b1, c0, c1 = sp.symbols("a0 a1 b0 b1 c0 c1")
ell = s - r * t
checks = 0


def check(name, expr):
    global checks
    assert sp.cancel(sp.expand(expr)) == 0, name
    checks += 1


for name, delta in (("node", s * t), ("cusp", t**2)):
    m3 = ell * delta
    old_input = a * U**2 + ell * b * U * V + delta * ell**2 * c * V**2
    new_input = delta * a * u**2 + b * u * v + c * v**2
    check(
        name + "_input_factor",
        old_input.subs({U: m3 * u, V: v}) - delta * ell**2 * new_input,
    )
    sigma_old = ell * (A * U**2 + B * U * m3 * V + C * m3**2 * V**2)
    sigma_new = m3 * (A * u**2 + B * u * v + C * v**2)
    check(
        name + "_hyperplane_factor",
        sigma_old.subs({U: m3 * u, V: v}) - delta * ell**2 * sigma_new,
    )

d = d0 + d1 * z
az, bz, cz = a0 + a1 * z, b0 + b1 * z, c0 + c1 * z
old_local = az * xi**2 + bz * xi + d * cz
new_local = d * az * y**2 + bz * y + cz
check("first_blowup_transport", old_local - d * new_local.subs(y, xi / d))
G0 = new_local.subs(z, 0)
G1 = sp.diff(new_local, z).subs(z, 0)
check("normal_jet_value", old_local.subs(z, 0) - d0 * G0.subs(y, xi / d0))
transport = d1 * G0 + d0 * G1 - d1 * y * sp.diff(G0, y)
check(
    "normal_jet_linear",
    sp.diff(old_local, z).subs(z, 0) - transport.subs(y, xi / d0),
)

node_kernel = [t * (1 - r * t), (1 + t**3) * v, t * v, t**2 * v]
node_expected = [1 - r * t, (1 + t**3) * w, t * w, t**2 * w]
for i, (q, expected) in enumerate(zip(node_kernel, node_expected)):
    check(f"node_inverse_kernel_blowup_{i}", q.subs(v, t * w) / t - expected)

cusp_kernel = [t**2 * (1 - r * t), v, t**2 * v, t**3 * v]
cusp_expected = [1 - r * t, w, t**2 * w, t**3 * w]
for i, (q, expected) in enumerate(zip(cusp_kernel, cusp_expected)):
    check(f"cusp_inverse_kernel_two_blowups_{i}", q.subs(v, t**2 * w) / t**2 - expected)

print(f"PASS: {checks} exact identities; node/cusp parameters are unspecialized.")
