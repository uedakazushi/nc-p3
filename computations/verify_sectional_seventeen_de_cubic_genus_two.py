"""Enumerate admissible trivalent root markings and check the local blowup forms."""
from itertools import permutations
from pathlib import Path
from runpy import run_path
from sympy import expand, symbols

data=run_path(str(Path(__file__).with_name("verify_sectional_seventeen_a_two_split_centre.py")))
roots=data["roots"]
gram=[[data["pairing"](a,b) for b in roots] for a in roots]
tags=[data["tag"][r] for r in roots]
admissible=[i for i,p in enumerate(tags) if min(p)>=0]
z,v,h,t = (0,0),(1,0),(1,1),(2,1)
def check(edges, automorphisms, expected_count, expected_rows):
    n=len(edges)+1
    adjacent=[[i for i in range(n) if (i,j) in edges or (j,i) in edges] for j in range(n)]
    def embeddings(path):
        j=len(path)
        if j==n:
            yield path
            return
        for i in admissible:
            if all(gram[i][k]==int(a in adjacent[j]) for a,k in enumerate(path)):
                yield from embeddings(path+(i,))
    rows=set()
    count=0
    for path in embeddings(()):
        count+=1
        assert not any(all(gram[i][j]==0 for j in path) for i in range(len(roots)))
        row=[tags[i] for i in path]
        contact=[j for j,_ in row]
        delta=0
        while max(contact)>0:
            j=next(i for i,m in enumerate(contact) if m>0)
            delta+=contact[j]-1
            contact[j]-=2
            for i in adjacent[j]:
                contact[i]+=1
        if 2<=delta<=3:
            rows.add(min(tuple(row[j] for j in p) for p in automorphisms))
    assert count==expected_count and rows==expected_rows

star={(0,1),(0,2),(0,3)}
check(star,[(0,)+a for a in permutations((1,2,3))],1440,
      {(z,z,v,t),(z,v,v,h),(v,z,z,h)})
check(star|{(3,4)},[(0,1,2,3,4),(0,2,1,3,4)],672,
      {(z,z,v,z,t),(z,z,h,v,z),(z,v,h,z,v),(v,z,z,z,h),(v,z,h,z,z)})
check(star|{(3,4),(2,5)},[(0,1,2,3,4,5),(0,1,3,2,5,4)],96,{(z,z,z,v,z,h)})
X,Y,Z=symbols("X Y Z")
for exponent in (2,3):
    assert expand((Z+Y**exponent/2)**2-Y**(2*exponent)/4-(Z**2+Z*Y**exponent))==0
assert expand(((Z*X)**2+(Z*Y)**3+(Z*Y)*Z**2)/Z**2-X**2-Z*(Y**3+Y))==0
print("D4/D5/E6 nef root embeddings, orthogonal complements, contact lists and blowup forms verified.")
