"""Check all integral conic pencil center budgets and the stationary degree bound."""
profiles = set()
for doubles in range(1,4):
    for simples in range(6):
        fixed = 2*doubles+simples-4
        extra = 4-doubles-simples
        if 0 <= fixed <= 1 and extra >= 0:
            profiles.add((fixed,doubles,simples,extra))
assert profiles == {(0,1,2,1),(0,2,0,2),(1,1,3,0),(1,2,1,1)}
assert [k for k in range(5) if 4-k <= 1] == [3,4]
print("PASS: four integral-pencil center profiles and the stationary conic incidence minimum")
