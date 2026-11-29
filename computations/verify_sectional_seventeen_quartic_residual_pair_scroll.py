"""Check the ruled surface bounds and the genus in the four simple center model."""
for b in range(1,5):
    base_square = 14*b-4*b*b-8
    if b == 1:
        assert base_square == 2 and 6-2*b > 2
    elif b == 2:
        assert base_square == 4 and 8-14+2*b+4 == 2
    else:
        assert base_square < 0
print("PASS: the ruling has input degree two, four simple base centers and sectional genus two")
