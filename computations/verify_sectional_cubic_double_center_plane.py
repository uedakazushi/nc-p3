"""Check the doubled base chart, plane coefficients, and the mark bound."""
from sympy import Matrix, symbols

u, v, w, h, k = symbols("u v w h k")
for section, exceptional_order in [(u*v, 1), (u**2*v, 2), (u**2*v**2, 4)]:
    pullback = (section.subs(v, w*u**2)/u**2).expand()
    assert pullback.as_powers_dict()[u] == exceptional_order
assert Matrix([[h**2,h*k],[h*k,k**2]])*Matrix([k,-h]) == Matrix([0,0])
assert 3 + 4*(7-3) < 20
assert 2+1+2 == 5 and 2+1 == 3 and 5+3 == 8
print("PASS: three exceptional orders, square-block syzygy and plane counts")
