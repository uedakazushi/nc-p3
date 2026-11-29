"""Check the ruled intersection numbers and degree-five multiplication ranks."""
from sympy import Matrix, Poly, symbols
t = symbols("t")

def multiplication(a,b,f,g):
    cols = [f*t**j for j in range(6-a)] + [g*t**j for j in range(6-b)]
    return Matrix([[Poly(col,t).nth(i) for col in cols] for i in range(6)])

for e in (2,4):
    beta = (8+e)//2
    n = beta-e
    assert -e+2*beta == 8 and beta-(3-n)==5
for a,b in [(3,5),(4,4)]:
    for common in range(1,a+1):
        f=(t-2)**common*(t-3)**(a-common)
        g=(t-2)**common*(t-5)**(b-common)
        assert multiplication(a,b,f,g).rank()==4-max(0,common-2)
    assert multiplication(a,b,0,(t-1)**b).rank()==6-b
print("PASS: elementary transforms, five-plane degrees and subresultant ranks")
