# 中心の型を割り当てない分岐排除

[主原稿](../../sections/corridor_direct.tex)。[次数による列挙](corridor-degree-audit.md)の Python 部分の冒頭から def types の直前までを取り、続けて下記のコードを置く。これを /tmp/direct.py に保存し `python3 /tmp/direct.py` を実行する。整数演算だけを使う。主次数の総当たり、欠損区間の比較、初回欠損が正となる列の個数、隣の中心の主次数を決める条件、直線外の中心数の下界は使わない。

moves の添字は列の出現ごとに付ける。反転しても列の順は変えない。force は主像に行く移動先の次数、high は二次以上を強制される中心の列番号、excess は二直線列の端に過剰接触が強制される列番号である。cub の第二成分は第二曲線上の逆欠損の下界である。非初回移動の出発曲線が三次以上となれない条件は共通部分の local で検査する。四段階の候補数を表示してから巡回を除く。残る四つは全て幾何学的に矛盾する。

## 半安定性に使う部分

[全参照](manuscript-links.md)の alldag に対し、次のコードで到達先を比較する。既存の証明と参照は保持する。数学版2702で従来の分岐排除225項目、半安定性240項目に対し、指定部分からは31項目と95項目である。ここに現れない暗黙の仮定や個別証明の正しさを件数で判定しない。

- [三つの低次数配置](../../sections/corridor_contact_rows.tex)の四直線の矛盾と[四本の三次列](../../sections/corridor_fifth_contact.tex)の直和の矛盾は、配置を与えて使う。七配置への帰着は不要である。
- [三次列の座標](../../sections/cubic_corridor_jets.tex)は第四成分の復元計算だけを使う。基底と制限の単射性は五重接触の節が与える。
- 各中心から後続直線への写像は[端支持の定理](../../sections/endpoint_plane_growth.tex)で単射であり、射影像が一次元以下なら直線成分の数から中心は有限である。曲面の被覆はこの段階で不要である。
- [自己対応の計算](../../sections/isolated_branch_blocks.tex)は[両側中心の排除](../../sections/exclude_two_sided_centers.tex)冒頭と階数15の計算に必要であり、主原稿の新証明から直接指定している。

```python
for z202 in ['lem:corridor-directions','lem:corridor-cubic-pair','thm:corridor-direct','thm:all-as-semistable','thm:unrestricted-corridor-exclusion']:
 print('test202',z202,len(gather([z202])))
dag202={k:set(v) for k,v in alldag.items()}
def reduced202(k):
    s=set()
    q=[k]
    while q:
        x=q.pop()
        if x not in s:
            s.add(x)
            q.extend(dag202.get(x,()))
    return s
dag202['thm:all-as-semistable'].remove('thm:unrestricted-corridor-exclusion')
dag202['thm:all-as-semistable'].add('thm:corridor-direct')
for x in ['prop:corridor-line-rows','cor:corridor-no-cubic-row']:
    dag202[x].remove('prop:corridor-unlabelled')
dag202['thm:cubic-corridor-jets'].remove('thm:final-pure-branch-frames')
for k in ['lem:corridor-plane-kernel','prop:isolated-branch-blocks']:
    dag202[k].remove('thm:no-moving-plane-pencils')
    dag202[k].add('thm:all-endpoint-ranks-two')
for k in ['thm:corridor-direct','thm:all-as-semistable']:
    print('test202 reduced',k,len(reduced202(k)))
    assert not reduced202(k)&{'thm:unrestricted-corridor-exclusion','prop:corridor-unlabelled','thm:finite-pure-relation-locus'}
    TopologicalSorter({x:dag202.get(x,set()) for x in reduced202(k)}).prepare()
```

## 多重集合の検査


```python
def moves(row,h):
    N=Counter(p for p,d in row)
    for i in N:
        group=[d for p,d in row if p==i]
        if sum(len(d)==2 for d in group)>1:return []
        if sum(defect(d)[1]<0 for d in group)>N[(i+2*h)%4]:return []
    cub=set()
    high=set()
    excess=set()
    for a,(p,d) in enumerate(row):
        cost=0
        force=[]
        for b,(q,w) in enumerate(row):
            for k in range(1,len(w)):
                if (q+h*(k-1))%4!=p or (a==b and k==1):continue
                cost+=w[k]
                if w[k]>1 or k==1 or k>1 and w[k-1]>1 and (w[k-2]<=2 or k==3):
                    force.append(w[k])
        if len(force)>1 or cost>3:return []
        if force and force[0]>=2:high.add(a)
        if len(d)==2 and N[p]==1:
            for q,w in row:
                if any((q+h*(j+1))%4==p and v < -1 and w[j]<=2
                       for j,v in enumerate(defect(w)[:-1])):excess.add(a)
        if force==[3] and len(d)>=4 and d[1]==3:
            cub.add((p,d[3]-3*d[2]+8))
    return [(cub,high,excess)]

def test(row):
    tot[0]+=1
    rev=tuple(map(opposite,row))
    for (left,H,X),(right,J,Y) in product(moves(row,1),moves(rev,-1)):
        if (H|J)&(X|Y):continue
        tot[1]+=1
        if any(p==q and a+b>5 for (p,a),(q,b) in product(left,right)):continue
        tot[2]+=1
        F=Counter(p for p,d in row)
        B=Counter(p for p,d in rev)
        if any(d==(1,3,1) and F[(p+2)%4]==B[(p+2)%4]==1 for p,d in row):continue
        tot[3]+=1
        sol.add(shape(row))
for F in supports:
 for B in supports:
    if any((sorted((p+j)%4 for p in F),sorted((p+j)%4 for p in B))<(sorted(F),sorted(B)) for j in Z):continue
    cover(F,B)
print(tot,len(sol))
for r in sorted(sol):print(r)

```

```text
Counter({0: 5740, 1: 42, 2: 13, 3: 5}) 4
((0, (1, 1)), (1, (1, 1)), (2, (1, 1)), (3, (1, 1)))
((0, (1, 1)), (1, (1, 2, 2, 1)), (2, (1, 1)), (3, (1, 2, 2, 1)))
((0, (1, 2, 1)), (1, (1, 2, 1)), (2, (1, 2, 1)), (3, (1, 2, 1)))
((0, (1, 3, 1)), (0, (1, 3, 1)), (2, (1, 3, 1)), (2, (1, 3, 1)))
```
