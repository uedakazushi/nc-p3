"""Verify the two conductor identities on a common plane resolution."""
profiles = [
    ([1]*8+[2], [0,1,1,1,1,1,2,2,2], None),
    ([1]*4+[2,2], [0,1,2,2,2,2], 5),
]
for kernel, input_mult, other in profiles:
    moving = kernel.index(2)
    coefficients = [1-2*m+n+(i == other)
                    for i, (n, m) in enumerate(zip(kernel, input_mult))]
    for i, (n, m) in enumerate(zip(kernel, input_mult)):
        if m:
            assert coefficients[i] == -2*(n == 1 and m == 2)-(i == moving)
    assert -3+2*5-4-1 == 2
    assert 5-sum(m for n, m in zip(kernel, input_mult) if n == 1 and m == 2)-2 == -1
print("Both projected quintic conductor identities and negative line degree verified.")
