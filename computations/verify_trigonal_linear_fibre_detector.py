"""Build and test the binary coefficient/jet matrix at a fixed input over QQ.

Each row of syzygies is one evaluated syzygy with its three binary
coefficients. Local rows already include the DVR basis change. A centre of
None denotes [1:0]; a rational centre c denotes [c:1].
"""
from sympy import Matrix, Poly, expand, eye, symbols, zeros

u,v,s = symbols("u v s")


def fibre_matrix(base_degrees, syzygy_degrees, syzygies, jets, threshold):
    monomials = [(i,u**a*v**(b-threshold-a)) for i,b in enumerate(base_degrees)
                 for a in range(b-threshold+1)]
    blocks = []
    for d, relation in zip(syzygy_degrees,syzygies):
        degree = d-threshold
        cols = [Poly(form*relation[i],u,v) for i,form in monomials]
        blocks.append(Matrix(degree+1,len(cols),
                             lambda j,k: cols[k].coeff_monomial(u**j*v**(degree-j))))
    for centre, order, local_row in jets:
        chart = {u:1,v:s} if centre is None else {u:centre+s,v:1}
        cols = [Poly(local_row[i]*form.subs(chart,simultaneous=True),s)
                for i,form in monomials]
        blocks.append(Matrix(order,len(cols),lambda j,k: cols[k].nth(j)))
    return Matrix.vstack(*blocks)


def check(b,d,syzygies,jets,length):
    for m in (1,2,3):
        matrix = fibre_matrix(b,d,syzygies,jets,m)
        cols = sum(b)-3*m+3
        assert matrix.shape==(cols+m-1+sum(row[1] for row in jets),cols)
        assert cols-matrix.rank()==max(0,length-m+1)


# Evaluated minors of degrees (3,3,4) give g=u*v^2 and primitive (1,2,u+v).
b=(3,3,4)
d=(4,6)
syzygies=((2*u,-u,0),(-(u+v)*v**2,0,v**2))
cross=Matrix(syzygies[0]).cross(Matrix(syzygies[1]))
assert (cross+u*v**2*Matrix([1,2,u+v])).applyfunc(expand)==zeros(3,1)
check(b,d,syzygies,[],3)
check(b,d,syzygies,[(0,1,(1,0,0)),(None,1,(0,1,0))],1)
check(b,d,syzygies,[(None,2,(s,0,0))],2)
check(b,d,syzygies,[(None,2,(-2,1,0))],3)
# Zero cubic components; the remaining quartic alone sets the uncorrected length.
syzygies=((u,0,0),(0,v**3,0))
check(b,d,syzygies,[(None,2,(1,0,1))],2)
# Two genuine degree-11 profiles, with independent factors at the two charts.
for b,d in [((3,3,5),(5,6)),((3,4,4),(5,6))]:
    syzygies=((u**(d[0]-b[0]),0,0),(0,v**(d[1]-b[1]),0))
    check(b,d,syzygies,[(0,1,(0,0,1)),(None,2,(0,0,s))],b[2]-2)
# Local determinant of multiplication by the moving plane on the order-e jet.
k0,k1,k2=symbols("k0 k1 k2")
for order in (1,2,3):
    shift=zeros(order)
    for j in range(order-1):
        shift[j+1,j]=1
    assert (k0*eye(order)+k1*shift+k2*shift**2).det()==k0**order
print("PASS relative degree matrices, both parameter charts, repeated jets, zero components and determinant multiplicities")
from math import comb
assert [comb(n+2,3) for n in [4,5]]==[20,35]

# Monic remainder coefficients generate the entries of the relation matrix
# for a three-generator finite algebra, also over a nonreduced base.
t=symbols("t")
c0,c1,c2,p0,p1,p2=symbols("c0:3 p0:3")
monic=t**3+c2*t**2+c1*t+c0
remainder=p0+p1*t+p2*t**2
relation_columns=[Poly(Poly(remainder*t**i,t).rem(Poly(monic,t)),t) for i in range(3)]
assert [relation_columns[0].nth(j) for j in range(3)]==[p0,p1,p2]
assert all(g.as_expr().subs({p0:0,p1:0,p2:0})==0 for g in relation_columns)
