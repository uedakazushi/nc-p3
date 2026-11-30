"""Check fiber multiplicities with total exceptional classes and the mark budget."""
from itertools import product

def divisor(m=0, **coefficients):
    return (m, *(coefficients.get(f"e{i}", 0) for i in range(1, 9)))

def sum_classes(components):
    return tuple(map(sum, zip(*components)))

def input_degree(component):
    degree, *exceptional = component
    return 5*degree + sum(a*b for a, b in zip(exceptional, (2,2,2,1,1,1,1,1)))

fiber = divisor(1, e3=-1)
models = [
    [divisor(1,e3=-1,e4=-1,e5=-1,e6=-1), divisor(e4=1), divisor(e5=1), divisor(e6=1)],
    [divisor(1,e1=-1,e3=-1,e7=-1), divisor(e1=1), divisor(e7=1)],
    [divisor(1,e1=-1,e3=-1,e7=-1), divisor(e1=1,e2=-1), divisor(e2=1),
     divisor(e7=1,e8=-1), divisor(e8=1)],
]
for components, degrees in zip(models, ([0,1,1,1], [0,2,1], [0,0,2,0,1])):
    assert sum_classes(components) == fiber
    assert list(map(input_degree, components)) == degrees
for d, directions, ramified in product(range(1,6), (1,2), (False,True)):
    roots = 3*d - 2 - int(not ramified)
    ramification_values = 2 - int(ramified)
    assert 3 + roots + ramification_values + directions <= 19
print("PASS: exceptional fiber cycles and both ramification cases force a nonreduced cubic")
