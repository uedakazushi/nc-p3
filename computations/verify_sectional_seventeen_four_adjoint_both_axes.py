"""Reconstruct special-fibre classes in the two successive blowup models."""
from itertools import product


def degrees(line_degree, plane_mult, original_mult, d0_mult):
    adjoint = 3 * line_degree - sum(plane_mult)
    input_degree = 2 * adjoint - sum(original_mult)
    kernel_degree = (adjoint + line_degree - sum(a*b for a,b in zip(plane_mult, d0_mult))
                     - original_mult[0])
    return input_degree, kernel_degree


def allocations(degrees_, coefficients):
    return [v for v in product(*(range(c + 1) for c in coefficients))
            if sum(m*h for m,h in zip(v, degrees_)) == 3]


# Plane centres are (i,i',j,j',*,*'); original centres are (A,A',s,t).
d0 = (1, 0, 1, 0, 0, 0)
zero6 = (0,) * 6
zero4 = (0,) * 4
for q in (0, 1):
    hb, _ = degrees(1, zero6, (1, q, 1, 0), d0)
    assert hb == 4-q
    assert allocations((hb, 1), (1, 1+q)) == ([ (1, 0) ] if q else [])
for k in (1, 2):
    hb, pb = degrees(1, (1, k-1, 0, 0, 0, 0), (0, 0, 1, 0), d0)
    assert (hb, pb) == (5-2*k, 3-k)
    assert allocations((hb, 2), (1, k)) == ([(1, 0)] if k == 1 else [(1, 1)])
assert degrees(0, (0, -1, 0, 0, 0, 0), zero4, d0) == (2, 1)
assert degrees(0, (-1, 1, 0, 0, 0, 0), zero4, d0) == (0, 1)
print("All four special-fibre classes, kernel degrees, and generic multiplicities verified.")
