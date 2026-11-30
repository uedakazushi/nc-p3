"""Verify the pencil, singular Cartier lengths and composite-case mark bounds."""
from math import comb

required_marks = 20-3
for k in (2,3):
    fixed_degree = 7-2*k
    assert fixed_degree in (1,3)
    for h in range(fixed_degree//2+1):
        section_degree = 5-k-h
        on_section = 3*section_degree+1
        if k == 3:
            assert 1+on_section+max(2*2,3) == 12 < required_marks
        elif h:
            assert 9+on_section <= 16 < required_marks
        else:
            assert (comb(5,2)-1)+on_section-fixed_degree == 16 < required_marks
# A local equation with no linear part costs at least four on either normalization.
assert min(2+2,2*2) > 3
print("PASS: common pencil, singular fixed-part multiplicities and composite secant bounds")
