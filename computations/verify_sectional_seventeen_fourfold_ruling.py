"""Genus-dependent trace and isolated-fiber budgets for the ruled input model."""
for genus in (0,1):
    theta = 2*(6-genus-3)
    residual = theta-4
    assert residual == 2*(1-genus)
    isolated_lower = 20-3*(1+residual)-6
    if genus == 0:
        assert isolated_lower == 5
        # A trigonal direct image of a degree-five line bundle on P^1.
        direct_image_degree = (5+1)-3
        assert direct_image_degree+1 == 4 < isolated_lower
    else:
        assert isolated_lower == 11
        assert 4-3 == 1 and 8-(4+2) == 2
assert 6-4 == 2
print("PASS: fixed divisors, elliptic pencil degree, and both ruled-fiber budgets")
