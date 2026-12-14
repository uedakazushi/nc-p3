"""Boundary stabilizers and balanced monomials in the quantum normalization."""
from itertools import permutations, product
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
from verify_quantum_square_intersection import support, CYCLES


def check_lie():
    for n in (2,3):
        T = support(range(n))
        # Only these pairs can occur in an off-diagonal infinitesimal stabilizer.
        pairs = [(a,b) for a,b in permutations(range(4),2)
                 if all(tuple(b if t==a else a if t==b else t for t in w) in T
                        for w in T if w[0]==a)]
        assert pairs == ([(2,3),(3,2)] if n==2 else [])
        inc = Matrix([[int(w[j]==a) for j in range(4) for a in range(4)] for w in T])
        diag = smith_normal_form(inc,domain=ZZ).diagonal()
        assert all(abs(x)==1 for x in diag if x)
    T = support([0,1])
    # Only the support pair 01 can have a prescribed next letter.
    for j in range(4):
        successors = {a:{w[(j+1)%4] for w in T if w[j]==a} for a in range(4)}
        assert [(a,v) for a,v in successors.items() if len(v)==1]==[(0,{1})]


def balanced(words):
    return len({tuple(sorted(c)) for c in zip(*words)})==1


def check_vertex():
    T = support(range(6))
    axes = list(zip(*support([0])))
    relative = {tuple(col.index(t) for col,t in zip(axes,w)):i for w,i in T.items()}
    assert [relative[tuple((v+1)%4 for v in w)] for w in relative if relative[w]==1]==[5]*4
    perm = []
    for i in range(6):
        w = next(w for w,c in relative.items() if c==i)
        perm.append(relative[tuple((v+1)%4 for v in w)])
    assert perm==[0,5,1,3,2,4]
    for w,i in relative.items():
        assert all(relative[tuple((v+j)%4 for v in w)]==i or i not in (0,3)
                   for j in range(4))
        if i not in (0,3):
            assert len(set(w))==3
            matches = [p for p in permutations(range(4)) if tuple(p[v] for v in w) in relative]
            assert len(matches)==4
            assert all((p[1]-p[0])%4==1 for p in matches)
    for words,powers in (
        (('0202','2020'),[3,3]),
        (('0013','1201','3122','2330'),[1]*4),
        (('0013','1201','0130','3302','2020'),[1,1,2,2,3])):
        a = [tuple(map(int,w)) for w in words]
        assert balanced(a)
        assert [relative[w] for w in a]==powers
    for i,j,k in product(range(4),range(4),range(2)):
        for rev1,rev2 in product(range(2),repeat=2):
            inv = (i+2*rev2*j+2*k)%4==0 and (j+2*rev1*i+2*k)%4==0
            assert inv==(i==j==2*k)


if __name__=='__main__':
    check_lie()
    check_vertex()
    print("PASS: possible stabilizer roots, diagonal lattices, normal characters and all vertex residues")
