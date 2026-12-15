"""Two diagonal blocks of the double-site system, exact over Q."""
import subprocess
import sympy as s
from verify_double_site_odd_matrix import system
from verify_double_site_blocks import reduce_pivots
from verify_double_site_extremes import tr

a,b,c,d,x,y,z,r,t,u,v,j,k=s.symbols('a b c d x y z r t u v j k')


def inputs():
    M=s.Matrix([[a,b],[c,d]])
    L=[s.eye(2),s.eye(2),M,M.T]
    T=[tr(x,y,z),tr(r,t+j,t-j),tr(x,z,y),tr(u,v+k,v-k)]
    # We impose the commutator equations in the determinantal ideals.
    return system(L,T,check_base=False)[0]


def split(H):
    B=s.eye(32)
    pairs=[(0,12),(1,14),(2,13),(3,15),(4,17),(5,16),
           (26,30),(27,31),(7,8),(10,11),(19,20),(22,23)]
    fixed=[6,9,18,21,24,25,28,29]
    P=s.Matrix.hstack(*[B[:,i]+B[:,l] for i,l in pairs],*[B[:,i] for i in fixed])
    A=s.Matrix.hstack(*[B[:,i]-B[:,l] for i,l in pairs])
    assert P.row_join(A).rank()==32
    rows=[]
    for i in range(4):
        for n in range(8):
            h=[(n>>l)%2 for l in (2,1,0)]
            h=[None]+h
            h=h[-i:]+h[:-i]
            h[0],h[2]=h[2],h[0]
            pos=h.index(None)
            h=h[pos:]+h[:pos]
            rows.append(8*pos+int(''.join(str(l) for l in h if l is not None),2))
    J=B[rows,:]
    assert J**2==B and J.trace()==8
    C=H.subs({j:0,k:0})
    assert (J*C*P+C*P).expand().is_zero_matrix and (J*C*A-C*A).expand().is_zero_matrix
    assert ((H-C)*A).expand().is_zero_matrix and ((J-B)*(H-C)).expand().is_zero_matrix
    blocks=[]
    for V in (P,A):
        F=C*V
        F=F[[i for i in range(32) if any(F.row(i))],:]
        G=reduce_pivots(F,s.Integer(1))
        assert F.cols-G.cols==8
        blocks.append(G)
    reduced=[]
    for M,rows in zip(blocks,([0,1,2,5],[0,1,2,3,4,5,6,7,8,9,11,13])):
        # Keep the whole row module, not just a submatrix giving lower bounds.
        for i in set(range(M.rows))-set(rows):
            assert not any(M.row(i)) or any(
                M.row(i)==sign*M.row(k) for k in rows for sign in (1,-1))
        reduced.append(M[rows,:])
    return tuple(reduced)


def code(name,M):
    return f'matrix {name}[{M.rows}][{M.cols}]='+','.join(
        str(z).replace('**','^') for z in M)+';'


def dimensions(P,A):
    src=['ring R=0,(x,y,z,r,t,u,v,a,b,c,d,h),dp;',code('P',P),code('A',A),
         'ideal I=2*(r*v-t*u)+c-b,h*(a*d-b*c)-1;', 'option(redSB);']
    for name in ['P','A']:
        for i in (2,3,4):
            src.append(f'ideal {name}{i}=std(I+minor({name},{i}));dim({name}{i});')
    src.extend(['ideal J=std(P4+ideal(b-c));',
                'dim(std(J+ideal(r,t,u,v)));',
                'dim(std(A4+ideal(b-c,r,t,u,v)));',
                'poly g=z*a-2*x*c-y*d;',
                'ideal E=(r-u)^2,(t-v)^2,x*g,(y+z)*g,(a+d)*g;',
                'size(reduce(E,J));',
                'ideal K=std(J+ideal(r-u,t-v));',
                'poly F=4*y*z*u^2-4*x*y*u*v-4*x*z*u*v+4*x^2*v^2-y^2*v^2+2*y*z*v^2-z^2*v^2+y*v*a-z*v*a-2*y*u*c+2*z*u*c-y*v*d+z*v*d-c^2+a*d;',
                'reduce(F,K);','quit;'])
    out=subprocess.run(['Singular','-q'],input='\n'.join(src),text=True,
                       capture_output=True,check=True)
    numbers=[l.strip() for l in out.stdout.splitlines() if l.strip() and not l.startswith('//')]
    assert numbers==['-1','3','6']*2+['-1','-1','0','0'],out
    print('PASS over Q: rank bounds in both blocks, skew exceptions and eliminants.')


def leading(H):
    M=H.subs({c:b,k:-j,r:u,t:v})
    D=M.diff(j)
    assert not D.free_symbols and D.rank()==8
    N=s.Matrix.hstack(*D.T.nullspace()).T*M*s.Matrix.hstack(*D.nullspace())
    N=N.expand()
    assert N.free_symbols<={x,y,z,a,b,d}
    assert N.subs({x:1,y:2,z:4,a:3,b:1,d:5}).rank()==16
    print('PASS over Q: leading rank 8 plus 16 at a point of g=0.')


if __name__=='__main__':
    H=inputs()
    dimensions(*split(H))
    leading(H)
