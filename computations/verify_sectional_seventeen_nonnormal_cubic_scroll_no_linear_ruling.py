"""Verify the conductor inequality on the normalization of the nonnormal cubic."""
def intersection(a, b):
    ap, af = a
    bp, bf = b
    return 3*ap*bp + ap*bf + af*bp

P = (1, 0)
J = (1, 4)
KY = (-2, 1)
old_conductor = (-P[0] - KY[0], -P[1] - KY[1])
assert old_conductor == (1, -1)
assert (intersection(J, J), intersection(P, J), intersection(J, KY)) == (11, 7, -13)
genus = 1 + (intersection(J, J) + intersection(J, KY)) // 2
old_degree = intersection(old_conductor, J)
graph_degree = 2*(4 - genus)
assert genus == 0 and (old_degree, graph_degree) == (6, 8)
print("Verified F1 ruling degree one: old conductor degree 6, graph conductor degree 8.")
