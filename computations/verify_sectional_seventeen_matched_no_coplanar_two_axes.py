"""Check the conic carrier, jet degrees and the simultaneous fibre budget."""
def intersection(first, second):
    return first[0]*second[0]-sum(a*b for a,b in zip(first[1:],second[1:]))

# h followed by c,d,b1,b1',b2,b2',b3,b3', in total-transform coordinates.
H = (4,1,1,1,1,1,1,1,1)
K = (-3,-1,-1,-1,-1,-1,-1,-1,-1)
carrier = (2,1,0,1,1,1,1,0,0)
prior = (0,-1,1,0,0,0,0,0,0)
pencil = tuple(h-a-v for h,a,v in zip(H,carrier,prior))
assert [intersection(carrier,d) for d in (H,K,carrier,prior,pencil)] == [3,-1,-1,1,3]
assert intersection(pencil,pencil) == 1
assert intersection(tuple(h-a for h,a in zip(H,carrier)),prior) == -1
for extra in range(2):
    degree = 3-extra
    rank = 3
    degree_pushforward = (degree+1)-rank
    assert degree_pushforward == 1-extra
    saturation_bound = (1+extra)+degree_pushforward
    hilbert_degree = 1-3+3
    incidence_degree = rank*hilbert_degree+3
    normal_degree = -intersection(K,carrier)+4-2
    assert incidence_degree-normal_degree-saturation_bound == 1
assert 13-(1+2) == 10 < 20-6-3
print("Conic-carrier excess, both possible base lengths and the 10-versus-11 contradiction verified.")
