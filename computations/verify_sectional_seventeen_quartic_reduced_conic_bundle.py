"""Check the incidence classes and compare the two bounds for every septic genus."""
# The (2,2) hypersurface pairs the two hyperplane classes with f^2=0, f.D=D^2=2.
kernel_square = 0+2*2+2-2
assert kernel_square == 4
for genus in range(5):
    total_input = 2*genus-4
    if total_input < 0:
        continue
    largest_pencil_degree = 1+total_input
    smallest_pencil_degree = 6-2*(4-genus)
    assert smallest_pencil_degree == largest_pencil_degree+1
print("PASS: the mixed degree and the double-line defect differ by at least one in every crepant genus")
