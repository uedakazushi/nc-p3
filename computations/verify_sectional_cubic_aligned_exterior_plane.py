"""Check the degrees and exceptional coefficients in the exterior-line plane."""
def input_degree(d, at_origin=0, simple=0):
    return 4*d - 2*at_origin - simple

assert input_degree(2, simple=4) == 4
for other_ruling in (False, True):
    assert input_degree(1, simple=2+int(other_ruling)) == 2-int(other_ruling)
for at_residual in (False, True):
    exceptional = 2 + int(at_residual) - 1
    section = input_degree(1, simple=2+int(at_residual))
    assert section + exceptional == 3
    # Three copies of Lambda, one plane conductor conic, the residual cycle.
    assert 3 + 2 + section + exceptional == 8
print("PASS: irreducible conic, split lines, both exceptional orders and plane degree eight")
