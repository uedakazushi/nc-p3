"""Distributed genus defects on A4+A1: enumerate all chains and their orthogonal root."""
from pathlib import Path
from runpy import run_path

data = run_path(str(Path(__file__).with_name("verify_sectional_seventeen_a_four_central_defect.py")))
gram, tag = data["gram"], data["tag"]
indices = range(len(gram))
profiles = set()
chains = 0
for b in indices:
    for c in indices:
        if gram[b][c] != 1:
            continue
        left = [a for a in indices if gram[a][b] == 1 and gram[a][c] == 0]
        right = [d for d in indices if gram[d][c] == 1 and gram[d][b] == 0]
        for a in left:
            for d in right:
                if a >= d or gram[a][d] != 0:
                    continue
                chains += 1
                path = (a, b, c, d)
                q = tuple(tag[i] for i in path)
                contacts = [j for j, _ in q]
                if any(min(pair) < 0 for pair in q) or sum(contacts) < 2:
                    continue
                for root in indices:
                    j, m = tag[root]
                    if j < 2 or m < 0 or any(gram[root][i] for i in path):
                        continue
                    # Unloading a single (-2)-curve adds j-1, j-3, ... .
                    single = sum(range(j - 1, 0, -2))
                    if single + data["increment"](contacts) <= 3:
                        profiles.add((min(q, q[::-1]), tag[root]))

z, v, h = (0, 0), (1, 0), (1, 1)
t, w, r = (2, 1), (2, 0), (3, 1)
assert chains == 25920
assert profiles == {
    ((z,z,z,t),w), ((z,z,v,h),t), ((z,z,t,z),w), ((z,v,z,h),r),
    ((v,z,z,v),t), ((v,z,z,h),r), ((v,z,z,t),t), ((v,z,v,h),t),
}
print("Verified all 25920 A4 chains and the eight distributed A4+A1 contact profiles.")
last = (v,z,v,h)
assert tuple(m for _, m in last[:3]) == (0,0,0)
assert [j for j, _ in last[:3]] == [1,0,1]

# Basis T, fibre, total exceptional over c, j, k on the blown-up F2.
from sympy import Matrix, diag
intersection = diag(1,1,-1,-1,-1)
intersection[:2,:2] = Matrix([[-2,1],[1,0]])
T, fibre, ec, ej, ek = tuple(Matrix.eye(5).columnspace())
P5 = 2*T + 4*fibre - ec - ej - ek
J = P5 + fibre
F = fibre - ec
assert 2*fibre + 2*T + 2*F - P5 == ej + ek - ec
def product(a,b):
    return (a.T * intersection * b)[0]
assert [product(J,e) for e in (ec,ej,ek,T,F)] == [1]*5
assert product(J, fibre-ej-ek) == 0
assert product(T, fibre-ej-ek) == 1
central = data["found"]
def horizontal_end(profile):
    return profile[0] if profile[1][1] == 1 else profile[3]
assert {row for row in central if horizontal_end(row)[0] == 0} == {
    (z,v,h,z), (z,h,v,v),
}
