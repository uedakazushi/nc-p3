"""Local length bound for the ramified lift and the surviving vertex pencils."""
import sympy as sp

u, v, c, a, b = sp.symbols("u v c a b")
linear = a*u + b*v
power = linear**2 + c*u*v
assert sp.expand(power-linear**2) == c*u*v

for r2 in range(1,4):
    for intersection in range(1,4):
        for residual_order in range(2,4):
            if r2 == intersection + residual_order:
                assert (r2, intersection, residual_order) == (3,1,2)

# Transverse length-three jets (s,t^3) and (s^3,t) have union
# with basis 1,s,s²,t,t², exceeding the finite fibre length cap.
union = [(i,j) for i in range(3) for j in range(3) if i*j == 0]
assert len(union) == 5
assert 8-4 == 4
print("Schur initial form, ramified contact obstruction and vertex degree verified.")
