"""Cross-check the anti-nef fixed cycles for the remaining exceptional diagrams."""
from sympy import Matrix, eye

for arm_lengths in ((1,2,2), (1,2,3), (1,2,4)):
    rank = 1 + sum(arm_lengths)
    cartan = 2*eye(rank)
    last = 0
    for length in arm_lengths:
        parent = 0
        for _ in range(length):
            last += 1
            cartan[last,parent] = cartan[parent,last] = -1
            parent = last
    # Add components with positive intersection until the cycle is anti-nef.
    cycle = Matrix([1]*rank)
    while any(i < 0 for i in cartan*cycle):
        index = next(i for i,value in enumerate(cartan*cycle) if value < 0)
        cycle[index] += 1
    degrees = cartan*cycle
    assert cycle.dot(degrees) == 2 and sum(degrees) == 1
    kernel = list(degrees).index(1)
    input_degrees = cartan*(2*cycle-eye(rank)[:,kernel])
    assert sum(input_degrees) == 1 and min(input_degrees) >= 0
    assert cycle[list(input_degrees).index(1)] == 3 > 2
print("PASS: each exceptional fundamental cycle imposes order three at a plane cusp of multiplicity two")
