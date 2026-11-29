"""Check adjunction and the effective-cycle lattice at a simple input base point."""

# Basis is the total transforms H0, P, D and the last exceptional E.
gram = ((9, 7, 3, 0), (7, 4, 2, 0), (3, 2, 0, 0), (0, 0, 0, -1))
def pairing(a, b):
    return sum(x*y*gram[i][j] for i, x in enumerate(a) for j, y in enumerate(b))
h0, p, d, e = [tuple(int(i == j) for i in range(4)) for j in range(4)]
h, m, k, z = (1, 0, 0, -1), (1, -1, 0, 0), (0, 0, -1, 1), (2, -2, -1, -1)
assert pairing(h,h) + pairing(h,k) == 6
assert pairing(m,m) == -1 and pairing(m,d) == 1
assert pairing(z,h) == 0 and pairing(z,e) == pairing(z,h0) == 1
assert pairing(z,p) == 4
assert all(pairing((t,1,0,-t),(t,1,1,-t-1))//2 + 1 == 4*(t+1)**2
           for t in (-1,0,1,2))
print("PASS: simple-base-point adjunction, Riemann--Roch and contracted divisor intersections")
