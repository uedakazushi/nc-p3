"""Exact Gale-pencil and sextuple interpolation regression examples."""
from sympy import Matrix, Rational, diag, prod, symbols

t = symbols("t")
roots = [0, 1, 2, 3, 4]
points = Matrix([[1]*5, roots, [r*r for r in roots]])
relations = Matrix.hstack(*points.nullspace()).T
weights = [1, 2, 3, 5, 7]
for value in (-2,5,8):
    diagonal = diag(*(a*prod(value-r for r in roots if r != root)
                      for root,a in zip(roots,weights)))
    matrix = points*diagonal*points.T
    pencil = relations*diagonal.inv()*relations.T
    assert 3-matrix.rank() == 2-pencil.rank()
six = [0, 1, 2, 3, 4, 5]
def interpolation_rank(parameters):
    rows = []
    for value, image in zip(parameters, six):
        w = [1,image,image*image]
        rows.append(w+[value*z for z in w])
    return Matrix(rows).rank()
assert interpolation_rank([x*x for x in six]) == 5
assert interpolation_rank([x**3 for x in six]) == 6
# Interpolate all six matched rank-one matrices, including their projective scales.
def barycentric(nodes):
    return [Rational(1, prod(a-b for b in nodes if b != a)) for a in nodes]

for nodes, generic_rank in (([x*x for x in six], 2), ([x**3 for x in six], 3)):
    source_relation = barycentric(nodes)
    target_relation = barycentric(six)
    scales = [target/source for target,source in zip(target_relation,source_relation)]
    basis_weights = barycentric(nodes[:5])
    for value,rank in ((nodes[5],1), (-1,generic_rank)):
        coefficients = [scales[i]*basis_weights[i]*
                        prod(value-node for j,node in enumerate(nodes[:5]) if j != i)
                        for i in range(5)]
        interpolated = points*diag(*coefficients)*points.T
        assert interpolated.rank() == rank
        if value == nodes[5]:
            last = Matrix([1, six[5], six[5]**2])
            assert interpolated == scales[5]*last*last.T

# Three independent rank-one values remain full rank away from the three nodes.
triple = Matrix([[1,1,1],[0,1,2],[0,1,4]])
lagrange = diag((t-1)*(t-2)/2, -t*(t-2), t*(t-1)/2)
assert (triple*lagrange*triple.T).det().subs(t,3) != 0
print("PASS: two-row pencil ranks, both six-mark tests and the junction interpolation")
