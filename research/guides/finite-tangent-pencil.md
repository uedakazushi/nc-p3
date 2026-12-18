# 接平面の二行列と一辺の次元

[主原稿](../../sections/finite_tangent_pencil.tex)。Python 3 と SymPy を使う。四文字を辞書順に並べ、両端の零式を除く。重根では消去後の八行に対し、行集合と列集合をそれぞれ辞書順として行集合を外側にした直積を0から数える。整数係数の組で小行列式を足し、必要な多項式を恒等的に得る。共通倍率、交代行列、二重根を含み、有限体への特殊化はない。

[非曲線状の上界](../../sections/finite_projected_plane_cycle.tex)では次の経路も使える。

- 最大値3以上の因子があり全中央支持4なら接次元3は反対核の純テンソルで除外され、接次元2で二次初期式がない。新しい系の前半を適用する。一般点だけで使う箇所では後半で十分である。
- 平面型の従属条件と曲線状の入力の次元下界75は cor:finite-as-minimal-component-unique から直接取る。自由な安定群は仮定しない。二枠の加算を要する箇所は印を指定して一意復元を使う。
- 従来の[四接平面の整合](../../sections/finite_opposite_plane_rigidity.tex)は四つの接平面の共通切断の記述を含み、独立の検算として残す。

```python
from itertools import combinations,product
from sympy import Matrix,symbols,expand
a,b,c,d,r=symbols('a b c d r')
B=Matrix([[a,b],[c,d]])
def matrix(A):
    C=Matrix(2,2,symbols('u:4'))
    D=Matrix(2,2,symbols('v:4'))
    M=Matrix([A[i,j]*C[k,l]+B[i,j]*D[k,l]-C[j,k]*A[l,i]-B[j,k]*D[l,i]
              for i,j,k,l in product(range(2),repeat=4)]).jacobian([*C,*D])
    return M[1:15,:]
def eliminate(M,I):
    H=M[I,:4]
    print('pivot',H.det())
    return M[:,4:]-M[:,:4]*H.inv()*M[I,4:]
L=eliminate(matrix(Matrix([[0,1],[r,0]])),[3,2,5,13])
x,y=symbols('x y')
assert L[1,:]==Matrix([[-b,0,a,0]]) and L[12,:]==Matrix([[0,d,0,-c]])
w=L*Matrix([a*x,c*y,b*x,d*y])
assert expand(w[8]+b**2*x-c**2*y)==0
assert expand((r*w[4]).subs({b:0,c:0})-a*d*(y-r*r*x))==0
close=[a*c*(b-c),-( -a*b*d+a*c*d*r-b*b*c*r+b*c*c),b*d*(b-c)]
for i,target in zip([0,4,6],close):
    assert expand(((r if i==4 else 1)*w[i]).subs({x:c*c,y:b*b})-(b+c*r)*target)==0
L=eliminate(matrix(Matrix([[1,1],[-1,0]])),[0,1,2,3])
L=L[[4,5,6,8,10,11,12,13],:]
def check(L,n,indices,targets):
    pairs=list(product(combinations(range(8),n),combinations(range(4),n)))
    minors=Matrix([L[list(pairs[i][0]),list(pairs[i][1])].det(method='domain-ge')
                   for i in indices])
    for f,coeff in targets:
        assert expand(Matrix(coeff).dot(minors)-f)==0
p=(a*d-b*c)*(b-c-d)
check(L,4,[0,1,3,5,7,10,15,20,26,35,37,40],[
 (2*p*(a-b),[0,0,1,0,0,0,0,0,0,0,0,0]),
 (p*(b+c),[0,0,-2,0,2,-2,-2,0,0,2,0,0]),
 (4*p*d,[-2,0,-5,4,8,-4,-4,0,0,8,4,0])])
q=a*(b-c)-b*c
check(L.subs(d,b-c),3,[0,1,3,4,5,24,25,36,44,85],[
 (q*a,[1,-1,0,0,2,0,0,0,0,-2]),
 (q*b,[-2,0,0,4,0,4,-2,0,0,-2]),
 (q*c,[-1,1,0,2,-2,2,-2,0,0,-2])])
print('identities OK',10+4+7+2*(4+2+1)+2*(2+1)+2)
```

```text
pivot r
pivot -2
identities OK 43
```

[主原稿の参照網](manuscript-links.md)の構築に続けて下記を実行できる。非曲線状の上界と有限二成分の参照先を上の通りに替え、残る参照を数える。明示的な参照についての比較で、数の減少だけから証明の正しさは従わない。

```python
for z207 in ['lem:finite-tangent-pencil','thm:finite-tangent-edge-direct','cor:finite-tangent-direct','thm:finite-noncurvilinear-bound','lem:finite-pair-direct']:
 print('test207',z207,len(gather([z207])))
dag207={k:set(v) for k,v in alldag.items()}
for x,y,z in [
 ('thm:finite-noncurvilinear-bound','thm:tangent-edge-forty-three','cor:finite-tangent-direct'),
 ('thm:finite-noncurvilinear-bound','thm:all-isolated-edge-descent','cor:finite-tangent-direct'),
 ('thm:plane-cycle-triple-only','thm:tangent-edge-forty-three','cor:finite-tangent-direct'),
 ('thm:plane-cycle-dependent','thm:finite-generic-edge-stabilizer','cor:finite-as-minimal-component-unique'),
 ('cor:curve-contraction-dimension','thm:finite-generic-edge-stabilizer','cor:finite-as-minimal-component-unique')]:
    dag207[x].discard(y)
    dag207[x].add(z)
def route207(k):
    q=[k]
    s=set()
    while q:
        x=q.pop()
        if x not in s:
            s.add(x)
            q.extend(dag207.get(x,()))
    assert 'cor:finite-tangent-direct' in s
    assert not s & {'thm:tangent-edge-forty-three','thm:finite-generic-edge-stabilizer'}
    TopologicalSorter({x:dag207.get(x,set()) for x in s}).prepare()
    print('short207',k,len(s))
for k in ['thm:finite-noncurvilinear-bound','lem:finite-pair-direct']:
    route207(k)
```

```text
test207 lem:finite-tangent-pencil 1
test207 thm:finite-tangent-edge-direct 46
test207 cor:finite-tangent-direct 372
test207 thm:finite-noncurvilinear-bound 1435
test207 lem:finite-pair-direct 1785
short207 thm:finite-noncurvilinear-bound 436
short207 lem:finite-pair-direct 1266
```
