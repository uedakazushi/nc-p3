"""Verify the fixed pencil and the cross-intersection in the triple-terminal case."""
# Coefficients are signed multiplicities in D0 - sum(m_i e_i).
first_axis = (1, 1, 1, 0)
assert 2*3 - sum(first_axis) == 3
# Before removing the exceptional coefficients (2P0-l)^2=7.
# F^2=5-c^2-(3-c)^2 bounds c between 1 and 2, and FD_B=2c-3.
for c in range(1, 3):
    fibre = (1, 1, c, 3-c)
    fsq = 7 - sum(v*v for v in fibre)
    assert fsq == -2*(c-1)*(c-2)
    assert fibre[2] - fibre[3] == 2*c-3
    assert (fsq >= 0 and fibre[2] >= fibre[3]) == (c == 2)
prior_B = first_axis[2] - first_axis[3]
terminal_B = first_axis[3]
assert (prior_B, terminal_B) == (1, 0)
# F and l' both have intersection zero with the first axis divisor.
assert 0 + 0 + 2*prior_B + 3*terminal_B == 2 != 3
print("Checked the fixed pencil class and the inconsistent first-axis degree.")
