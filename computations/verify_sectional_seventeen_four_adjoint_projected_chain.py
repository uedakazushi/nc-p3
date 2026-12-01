"""Verify the Cayley chain classes, terminal allocation and universal jet formula."""
from itertools import product

# In the chosen basis P0,l,n,k, intersect P0 with a line in 1,
# transverse diagonal pairs in 1 and each with itself in -1.
assert 3+2*1-1 == 4
l_coeff = (-1, 0, 0, -1)
n_coeff = (-1, -1, 0, 0)
d1 = (1, -1, 0, 0)
d2 = (0, 1, -1, 0)
assert tuple(map(sum, zip(l_coeff, n_coeff, d1, d2))) == (-1, -1, -1, -1)
assert 3*3 > 4

# Axis missing e3. If s is on k, both have the same direction.
# The lone terminal e_s has just been ruled out by the local intersection >=9.
admissible = []
for on_k, m_k, m_s in product((False, True), range(4), range(4)):
    if (2-int(on_k))*m_k + m_s != 3:
        continue
    if not m_k or (on_k and not m_s):
        continue
    admissible.append((on_k, m_k, m_s))
assert admissible == [(False, 1, 1), (True, 1, 2), (True, 2, 1)]

# Test the universal scalar 2-jet by each monomial separately. Polynomials in t
# are stored as coefficient triples; terms of degree >=3 are discarded.
def times(p, q):
    return tuple(sum(p[j]*q[i-j] for j in range(i+1)) for i in range(3))


one, x = (1, 0, 0), (0, 1, 0)
for c, b in product((-1, 0, 1, 2), repeat=2):
    y = (0, c, b)
    assert [one, x, y, times(x, x), times(x, y), times(y, y)] == [
        (1, 0, 0), (0, 1, 0), (0, c, b), (0, 0, 1), (0, 0, c), (0, 0, c*c)
    ]
print("Checked projection class, axis allocations and the terminal 2-jet.")
