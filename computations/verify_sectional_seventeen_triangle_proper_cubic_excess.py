"""Intersection and excess degrees on the eight-input-centre quartic model.

The basis is the plane line followed by the total exceptional classes of
c,d,b1,b1',b2,b2',b3,b3'. All arithmetic is integral.
"""

def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def dot(a, b):
    return a[0] * b[0] - sum(x * y for x, y in zip(a[1:], b[1:]))


def chi_divisor(curve, canonical):
    return -(dot(curve, curve) + dot(canonical, curve)) // 2


H = (4, -1, -1, -1, -1, -1, -1, -1, -1)
K = (-3, 1, 1, 1, 1, 1, 1, 1, 1)
F = (3, -2, -1, -1, -1, -1, -1, 0, 0)
E = (0, 1, 0, 0, 0, 0, 0, 0, 0)
G = add(H, neg(F))
B = add(G, neg(E))
assert (dot(H, H), dot(H, K), dot(F, F)) == (8, -4, 0)
assert (dot(H, G), dot(F, G), dot(F, E), dot(F, B)) == (3, 5, 2, 3)
assert (dot(G, G), dot(K, G), chi_divisor(G, K)) == (-2, -2, 2)
assert (dot(H, B), chi_divisor(B, K)) == (2, 1)
for through in (False, True):
    line = (1, -int(through), 0, 0, 0, 0, 0, -1, -1)
    assert G == add(line, add(E, E) if through else E)
    assert (dot(H, line), dot(F, line), dot(line, E)) == (
        (1, 1, 1) if through else (2, 3, 0))
    print('m through c', through, 'degrees on m for H and F', dot(H, line), dot(F, line))

deg_double_push = chi_divisor(B, K) + dot(F, B) - 2
rank_H_push = dot(H, G)
deg_H_push = chi_divisor(G, K) - rank_H_push + rank_H_push
incidence_degree = 3 * deg_H_push + rank_H_push
normal_degree = -dot(K, G) + 4 - 2
min_persistent = incidence_degree - normal_degree - deg_double_push
assert (deg_double_push, deg_H_push, incidence_degree, normal_degree, min_persistent) == (2, 2, 9, 4, 3)
assert (20 - 6 - 3) + min_persistent > 13
print('isolated plus excess', 20 - 6 - 3, min_persistent, 'general length', 13)
