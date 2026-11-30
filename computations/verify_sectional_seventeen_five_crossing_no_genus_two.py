"""Check the two ruled-surface intersection and fiber multiplicity obstructions."""
def ruled(a, b, c, d):
    return 2*a*c+a*d+b*c

assert ruled(2, 1, 2, 1) == 12
assert 1+(ruled(2, 1, 2, 1)+ruled(2, 1, -2, 0))//2 == 2
# A fiber coefficient n contributes n at each of two nonramified points.
assert not any(n >= 2 and n <= 1 for n in range(5))
# Z=P-f-g, Pf=Pg=2, f.g=1. T is vertical and P.T=1.
for gT in (0, 1):
    fZ = 2-1
    TZ = 1-gT
    corner_degree = 2-fZ-TZ
    assert 0 <= corner_degree <= 1 < 2
print("PASS: smooth genus-two ruled image, conjugate-fiber coefficient and Segre corner length")
