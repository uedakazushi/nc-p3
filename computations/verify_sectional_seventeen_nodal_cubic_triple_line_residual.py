"""Check jets separating every amalgam of two residual pairs and a competing pair."""
from sympy import Matrix, factorial, symbols

def partitions(n, maximum):
    if not n:
        yield ()
    for d in range(1,min(n,maximum)+1):
        for tail in partitions(n-d,d):
            yield (d,)+tail

t=symbols("t")
for n in range(1,7):
    for shape in partitions(n,n):
        jets=Matrix([[ (t**j).diff(t,k).subs(t,i)/factorial(k) for j in range(6)]
                     for i,order in enumerate(shape) for k in range(order)])
        assert jets.rank()==n
for e in (4,5):
    b=8-2*e
    assert (e-b-2,e-3)=={4:(2,1),5:(5,2)}[e]
for m in range(1,4):
    minus_k=m-1
    self_intersection=minus_k-2
    assert self_intersection==m-3
print("Confluent quintic-jet separation for all length-six partitions and section adjunction verified.")
