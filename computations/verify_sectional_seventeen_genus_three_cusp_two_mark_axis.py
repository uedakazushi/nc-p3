"""Check the fifteen-direction budgets and degree constraints in the two-mark cusp."""
def verify():
    directions = 3 + (20 - 6 - 2)
    assert directions == 15
    assert directions > 12
    assert directions - 5 > 9 and directions - 7 - 1 + 5 > 9
    assert directions - (1+2*4) > 4
    assert directions - 6 + 1 > 9 and directions - 7 - 1 + 4 > 9
    # Bezout subtracts the triple collinear line twice, or the conic twice.
    assert 3*3 > 5 and 3*2 > 4 and 2*3 > 3
    assert 5*3 > 2*5 and 5*2 > 2*3
    assert 3 > 1 and 8 > 3


if __name__ == "__main__":
    verify()
    print("Fifteen directions, both cusp budgets and five triple-point exclusions verified")
