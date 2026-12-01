"""Check the dimension budgets for the two deficient evaluation strata."""
surface_dim = 22
flag_dim = surface_dim+9
one_drop = surface_dim+2+4+1
# Free divisor T in Sym^5(C), or a degree-two effective class and its linear system.
two_drop = max(22+5+1,22+2+2+2,21+2+2+2+1,21+2+4+1)
assert (flag_dim,one_drop,two_drop)==(31,29,28)
assert max(one_drop+1,two_drop+2)<flag_dim
assert 10-2==8 and 20-6-8==6
print("Defect strata with plane choices have dimension at most 30; incidence requires 31.")
