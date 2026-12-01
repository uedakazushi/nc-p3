"""Enumerate irreducible low-degree section profiles after the rank-one pencil bound."""
rows = set()
for d in range(1,4):
    for n3,ns in ((0,0),(1,0),(1,1)):
        m = d+2-n3-ns
        if m > 3:
            continue
        for a in range(d):
            p = d+1-n3-a
            if p >= m or p <= 1:
                rows.add((d,d-1,n3,ns,m,a,p))
assert rows == {
    (1,0,1,0,2,0,1),(1,0,1,1,1,0,1),
    (2,1,1,0,3,1,1),(2,1,1,1,2,0,2),(2,1,1,1,2,1,1),
    (3,2,1,1,3,0,3),(3,2,1,1,3,2,1)
}
assert {(r[0],r[4]) for r in rows if not r[3]} == {(1,2),(2,3)}
print("All seven low-degree profiles and both critical horizontal-section classes verified.")
