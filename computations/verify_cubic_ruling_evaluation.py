"""Riemann--Roch degree of the evaluation bundle from both ruled models."""
for genus, squares, total in [(2,7,5),(3,7,7)]:
    # J=3E+4f on F1; multiplicities (2,1,1,1) or seven ones.
    assert -9+24-squares==8
    canonical_intersection=-3-8+total
    chi=1+(8-canonical_intersection)//2
    assert chi-4==6-genus
assert (8+1-3)-2 == 4
print("Trigonal evaluation degrees 4, 3 and quadratic genus-three degree 4 checked.")
for genus, mults in [(2,[2,1,1,1]),(3,[1]*7)]:
    fixed = sum(m*(m+1)//2 for m in mults)
    assert sum([4,3,2,1])-fixed == 6-genus
