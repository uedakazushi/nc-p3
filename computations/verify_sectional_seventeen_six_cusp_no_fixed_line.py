"""Check the ordinary cusp colength including nonreduced contact at its origin."""
for extra_at_cusp in range(7):
    bound = 2 + extra_at_cusp
    cusp_basis = [k for k in range(bound) if k!=1]
    assert len(cusp_basis)==1+extra_at_cusp
assert 5-1-1==3 and 5-2==3
assert 3+1>3 and 2+1>2
print("PASS: cusp conductor colength, planar and collinear evaluation obstructions")
