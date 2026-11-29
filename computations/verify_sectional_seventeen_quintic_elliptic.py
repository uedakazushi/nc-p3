"""Recompute the numerical alternatives for a sectional-genus-one quintic."""
kernel_square, mixed, input_square = 5, 7, 8
options = [k for k in range(1, 2*mixed+1)
           if 2*mixed*k-kernel_square*k*k >= input_square]
assert options == [1, 2]
assert [2*mixed*k-kernel_square*k*k-input_square for k in options] == [1, 0]
assert [(e, 4-e//2, 3-e//2) for e in range(0, 7, 2)] == [
    (0, 4, 3), (2, 3, 2), (4, 2, 1), (6, 1, 0)]
squares = [s for s in range(input_square, mixed**2//kernel_square+1)
           if (s-mixed) % 2 == 0]
assert squares == [9]
d_square = squares[0]-2*mixed+kernel_square
ld = mixed-kernel_square
assert (d_square, ld) == (0, 2)
assert 1+(d_square+ld)//2 == 2
assert [s for s in range(-5, 1) if (s-1) % 2 == 0 and s-1 >= -2] == [-1]
print("PASS: elliptic ruling degrees, anticanonical parity, pencil intersections and exceptional line")
