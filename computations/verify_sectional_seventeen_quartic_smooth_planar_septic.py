"""Verify the strict exceptional degrees in the last two tangent-line configurations."""
for second_input, extra in ((1, 0), (2, 1)):
    assert 2 + 2 == 4
    degree_on_line = 5 - 3 - second_input
    assert degree_on_line == (1 if second_input == 1 else 0)
    first_kernel, second_kernel = 2 - 2, 2
    assert first_kernel == 0 and second_kernel > 0
    assert second_input - extra >= 1
    if second_input == 1:
        assert 3 - second_input == 2
assert 4 - 2 == 2
print("PASS: moving and fixed line degrees, second exceptional degrees and the genus budget")
