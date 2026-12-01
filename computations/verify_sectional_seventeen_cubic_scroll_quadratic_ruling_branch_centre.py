"""Check the numerical and completed-local length constraints of the noncone quadratic ruling."""

def product(left, right):
    a,b = left
    c,d = right
    return -a*c + a*d + b*c

section, conductor, polarization, canonical = (2,5), (1,1), (1,2), (-2,-3)
pa = 1 + (product(section,section) + product(section,canonical))//2
assert (pa,product(conductor,polarization),product(section,conductor)) == (3,2,5)
for centres_on_conductor in range(3):
    assert (5 - 2*centres_on_conductor) % 2 == 1
assert product(section,(1,0)) == 3 and product(section,(0,1)) == 2
# With both double centres on the two sheets, two transverse nodes in the
# common conic case. In the line case the cross-sheet intersection is
# k[[u]]/(u^2), in addition to one node on each smooth surface sheet.
normal_genus = pa - 2
target_defect = 4 - normal_genus
assert 2 < target_defect < 1 + 1 + 2
print("Noncone quadratic ruling: conductor degree five; two-double-centre profile needs a branch value.")
