"""Test ambient lifting on the jet-rank and ramification strata of the residual charts."""
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

from sympy import GF, Matrix, expand

family = run_path(str(Path(__file__).with_name(
    "verify_sectional_seventeen_contracted_multiplication.py")))
x, y, z = (family[q] for q in ("x", "y", "z"))
pairs = list(combinations_with_replacement(range(4), 2))
field = GF(101)


def check_lift(forms, kernel):
    products = family["columns"](
        [forms[i]*forms[j]*k for i, j in pairs for k in kernel], 11)
    relations = products.to_DM().convert_to(field).nullspace().to_Matrix()
    assert relations.rows == 4
    symmetry = Matrix([[int(a == i)*relations[h, 4*v+j]
                        - int(a == j)*relations[h, 4*v+i]
                        for a in range(4) for h in range(4)]
                       for i, j in combinations(range(4), 2) for v in range(10)])
    assert symmetry.to_DM().convert_to(field).rank() == 16


for r, beta, jet_rank in product((1, 2), (0, 1, -2), (1, 2)):
    base = (z-x)*(z-r*x)
    U = (x+y)**2
    V = y**2+beta*y*(x+y)
    axis_head = 3*U + (V if jet_rank == 2 else 0)
    forms = [
        x**2*base+(U-x**2)*z**2+y*z*(4*x**2+2*x*y+y**2)+3*x**2*y**2,
        V*z**2+y*z*(x**2+5*x*y+3*y**2)+x*y*(2*x*y+3*x**2),
        y*(U*z+2*x**3+5*x**2*y),
        y*(axis_head*z+4*x**3+3*x**2*y),
    ]
    k0 = x*base+y*z**2+y**2*z+2*x*y*z+3*x**2*y+5*x*y**2
    kernel = [k0, x**2*y, x*y**2, y*(x+y)*z]
    assert [expand(f).coeff(z, 2) for f in forms[:2]] == [U.expand(), V.expand()]
    for f in forms:
        assert f.subs({x: 0, y: 1, z: 0}) == 0
        assert f.diff(x).subs({x: 0, y: 1, z: 0}) == 0
    check_lift(forms, kernel)

# Coincident charts on the dependent-jet boundary l(O)=0.
for r in (1, 2):
    change = (z-x)*(z-r*x)-(z-x)*(z-2*x)
    forms = [f.subs(family["t"], 2) for f in family["forms"]]
    forms[0] += x**2*change
    forms[2] = y*x**2*(3*x+2*y)
    check_lift(forms, [family["kernel"]+x*change, x**2*y, x*y**2, x*y*z])

print("Separate gamma: 12 exact full-column-rank witnesses, including both special ramification loci.")
print("Coincident gamma: 2 further witnesses on the dependent-jet boundary.")
