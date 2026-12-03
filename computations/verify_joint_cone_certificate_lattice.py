"""Exact lattice restriction for width d=2,3,4 and joint two-cone seeds.

Only virtual K0 classes are computed. This does not assert any module
filtrations or their existence on a specified cut.
"""
from math import comb

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form


cartan = sp.Matrix(4, 4, lambda j, i: comb(3+j-i, 3))
action = -cartan*cartan.inv().T
basis = sp.Matrix([[0,0,0,1], [0,0,1,1], [0,1,2,1], [1,3,3,1]])
lower = sp.Matrix(4, 4, lambda j, i: int(j == i+1))
delta = sp.ones(4, 1)
difference = action-sp.eye(4)
assert basis.inv()*action*basis == (sp.eye(4)+lower)**4
assert basis[:,3] == delta
reverse = sp.eye(4)[::-1,:]

for width in (2,3,4):
    k = width-1
    v = width*cartan[:,0]-cartan[:,1]
    w = width*cartan[:,1]-cartan[:,2]
    c = v-w
    assert basis.inv()*v == sp.Matrix([k,3*k+1,3*k+2,k+1])
    assert basis.inv()*w == sp.Matrix([k,2*k+1,k+1,0])
    assert 6*(difference*w-4*c)-9*difference*c+2*difference**2*c == 2*k*delta
    assert sp.Matrix.hstack(*(action**i*v for i in range(4))).rank() == 4
    orbit = sp.Matrix.hstack(*(basis.inv()*action**i*seed for i in range(4)
                              for seed in (v,w)))
    lower_basis = hermite_normal_form(reverse*orbit)[::-1, ::-1]
    assert lower_basis.is_lower
    assert list(lower_basis.diagonal()) == [k,k,2*k,2*k]
    print(f"width {width}: joint-orbit lattice meets the fixed line in {2*k} Z delta")
print("PASS over ZZ; no existence or purity inferred from virtual classes.")

# Successive differences on an ordinary linear flag give the four actual
# generator classes; their filtrations are established by the sheaf proof.
for width in (2,3,4):
    w = width*cartan[:,1]-cartan[:,2]
    v = width*cartan[:,0]-cartan[:,1]
    unit_twist = basis*(sp.eye(4)+lower)*basis.inv()
    cut = unit_twist-sp.eye(4)
    flag = sp.Matrix.hstack(*(cut**i*w for i in range(4)))
    assert unit_twist*w == v
    assert flag[:,3] == (width-1)*delta
    assert all(n >= 0 for n in flag) and flag.rank() == 4
    assert action*flag == flag*(sp.eye(4)+lower)**4
print("PASS ordinary linear flags for both column cones in all three widths")

# The normal-flag column's truncated dimensions satisfy Pascal's exact sequences.
def flag_dimension(level, twist):
    return sp.Matrix([4*comb(j+twist+2,3-level)-comb(j+twist+1,3-level) for j in range(4)])

for level in range(3):
    for twist in range(9):
        assert flag_dimension(level,twist+1)-flag_dimension(level,twist)==flag_dimension(level+1,twist)
assert flag_dimension(3,0)==3*delta
assert flag_dimension(0,0)==4*cartan[:,1]-cartan[:,2]
assert flag_dimension(0,1)==4*cartan[:,0]-cartan[:,1]
print("PASS four dimension types of full-column normal flags and their two seeds")
