# 全成分群の元の位数と一辺の例外点

[主原稿](../../sections/edge_large_diagonal.tex)。[一辺からの延長](../../sections/universal_edge_extension.tex)で二位置だけを使える。[安定群の最大位数](../../sections/sharp_finite_stabilizer.tex)は群全体が有限な場合を扱う。今回の位数8の上界は成分群の各元に関する。

次のブロックは Python 3 と SymPy で実行する。入力は全て整数で、rank は有理数体の階数である。H は指標群の巡回因子の位数である。四つの相異なる文字の差で生成されるので四生成を要する位数16の群は現れない。generates は部分群に次の生成元の全平行移動を加え、perms は各生成元の位数を割る像を全て走らせて全射だけを取る。trans は零を含むよう平行移動する全ての方法から最小のものを取る。二組の平行移動は独立、群の自己同型は同時に行う。

十六項を重みで分け、単独の項と実際に選んだ台の補集合の双方で行と列の重複を排除する。行格子を計算するときは各四つ組で最後の座標だけを落とす。検査中の assert は、残った全入力での関係の各次元と未使用対の数を確認する。未使用対を対角へ移す p は第二位置の置換である。出力前半は各群について平行移動を除いた四元集合数、自己同型数、残る候補の台の大きさ別の個数。後半の bound は三次交差の次元の上界である。各関係の台全体で係数が非零という定義以外に係数の値は使わず、上界で落ちるものだけを除く。最後に位数16の一辺の六組を添字0始まりで表示する。

```python
from itertools import product,combinations,permutations
from collections import Counter,defaultdict
import sympy as sp
cases=defaultdict(list)
def run(H):
    G=list(product(*(range(n) for n in H)))
    z=G[0]
    def add(a,b):return tuple((i+j)%n for i,j,n in zip(a,b,H))
    def sub(a,b):return tuple((i-j)%n for i,j,n in zip(a,b,H))
    def generates(A):
        S={z}
        for a in A:
            Q=set()
            for b in S:
                while b not in Q:
                    Q.add(b)
                    b=add(b,a)
            S=Q
        return len(S)==len(G)
    def trans(A):return min(tuple(sorted(sub(x,g) for x in A)) for g in A)
    perms=[]
    for images in product(G,repeat=len(H)):
        if any(v*e%n for a,e in zip(images,H) for v,n in zip(a,H)):continue
        if generates(images):
            perms.append({a:tuple(sum(u*v[i] for u,v in zip(a,images))%n for i,n in enumerate(H)) for a in G})
    V=sorted({trans((z,)+a) for a in combinations(G[1:],3) if generates(a)})
    red={a:[trans([f[x] for x in a]) for f in perms] for a in V}
    good=Counter()
    for A in V:
        if min(red[A])!=A:continue
        for B in V:
            if min(zip(red[A],red[B]))!=(A,B):continue
            lines=defaultdict(list)
            for i,j in product(range(4),repeat=2):lines[add(A[i],B[j])].append((i,j))
            if len(lines)>10:continue
            part=tuple(sorted(len(t) for t in lines.values() if len(t)>1))
            rows=[]
            for t in lines.values():
                i,j=t[0]
                for k,l in t[1:]:
                    rows.append([int(i==a)-int(k==a) for a in range(3)]+[int(j==a)-int(l==a) for a in range(3)])
            if sp.Matrix(rows).rank()<6:continue
            unused=[t[0] for t in lines.values() if len(t)==1]
            if any(len(set(r))<len(unused) for r in zip(*unused)): continue
            assert max(part)<=3
            assert sum(t-1 for t in part)>=6
            for counts in product(*[range(len(t)) for t in lines.values()]):
                if sum(counts)!=6:continue
                if sum(len(t) for t,n in zip(lines.values(),counts) if n)<12:continue
                assert max(counts)==1
                slots=[t for t,n in zip(lines.values(),counts) if n]
                for M in product(*[[u for i in range(2,len(t)+1) for u in combinations(t,i)] for t in slots]):
                    U=[ij for ij in product(range(4),repeat=2) if all(ij not in r for r in M)]
                    if any(len(set(y))<len(U) for y in zip(*U)):continue
                    mat=[]
                    for t in M:
                        i,j=t[0]
                        for k,l in t[1:]:
                            mat.append([int(i==a)-int(k==a) for a in range(3)]+[int(j==a)-int(l==a) for a in range(3)])
                    if sp.Matrix(mat).rank()<6:continue
                    assert len(U) in (3,4)
                    p={b:a for a,b in U}
                    p.update(zip(set(range(4))-p.keys(),set(range(4))-set(p.values())))
                    M=tuple(tuple((a,p[b]) for a,b in t) for t in M)
                    cases[H].append(M)
                    good[tuple(sorted(map(len,M)))]+=1
    print(H,len(V),len(perms),good)
for H in [(16,),(2,8),(4,4),(2,2,4),(15,),(14,),(13,),(12,),(2,6),(11,),(10,),(9,),(3,3)]:run(H)

def act(p,M):return tuple(tuple((p[a],p[b]) for a,b in t) for t in M)
def bound(X,Y):
    M={i:r for r in X for i in r}
    N={i:r for r in Y for i in r}
    left=set(product(range(4),repeat=3))
    count=0
    while left:
        p=left.pop()
        stack=[p]
        ok=True
        while stack:
            a,b,c=stack.pop()
            nxt=[]
            if (a,b) not in M:ok=False
            else:nxt.extend((*q,c) for q in M[a,b])
            if (b,c) not in N:ok=False
            else:nxt.extend((a,*q) for q in N[b,c])
            for x in nxt:
                if x in left:
                    left.remove(x)
                    stack.append(x)
        if ok:count+=1
    return count
for H,L in cases.items():
    print(H,len(L))
    U=Counter()
    for X,Y,p in product(L,L,permutations(range(4))):
        n=bound(X,act(p,Y))
        U[n]+=1
    print(U)
    if H==(4,4):
        assert len(L)==1 and all(len(t)==2 for t in L[0])
        print(L[0])
    else:assert max(U)<4
assert set(cases)=={(4,4),(13,),(10,),(9,)}
```

```text
(16,) 106 8 Counter()
(2, 8) 90 16 Counter()
(4, 4) 88 96 Counter({(2, 2, 2, 2, 2, 2): 1})
(2, 2, 4) 56 192 Counter()
(15,) 90 8 Counter()
(14,) 68 6 Counter()
(13,) 55 12 Counter({(2, 2, 2, 2, 2, 2): 2})
(12,) 39 4 Counter()
(2, 6) 35 12 Counter()
(11,) 30 10 Counter()
(10,) 21 4 Counter({(2, 2, 2, 2, 2, 2): 3})
(9,) 14 6 Counter({(2, 2, 2, 2, 2, 3): 8})
(3, 3) 14 48 Counter()
(4, 4) 1
Counter({0: 12, 4: 12})
(((0, 2), (3, 1)), ((0, 3), (1, 2)), ((0, 1), (2, 3)), ((1, 3), (2, 0)), ((1, 0), (3, 2)), ((2, 1), (3, 0)))
(13,) 2
Counter({0: 72, 1: 18, 2: 3, 3: 3})
(10,) 3
Counter({0: 186, 1: 24, 2: 3, 3: 3})
(9,) 8
Counter({0: 1440, 1: 81, 2: 10, 3: 5})
```
