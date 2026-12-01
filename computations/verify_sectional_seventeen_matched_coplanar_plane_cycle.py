"""Check the transfer of the matched fibre budget to two exterior axes."""
capacity = {2:(0,2,9,7,4), 3:(6,9,4,0,0), 4:(1,6,4,0,0)}
all_profiles = sum(sum(row) for row in capacity.values())
threshold = 20 - 2*3 - (13-2)
assert threshold == 3 and all_profiles == 52
admissible = {x:sum(row[threshold:]) for x,row in capacity.items()}
assert admissible == {2:11, 3:0, 4:0}
assert capacity[2][3:] == (7,4)
assert all_profiles-sum(admissible.values()) == 41
print("Coplanar pairs: at most 11 profiles. The other 41 require noncoplanar concurrency.")
