"""Check the three disjoint-section identities and the four-column tensor rows."""
import sympy as sp

def factor_rows(parameters, denominators, h, f, second_cut, c=None, d=None):
    """Each matrix row pairs with flattened coefficients of l1 tensor l2."""
    if second_cut not in ("secant","tangent"):
        raise ValueError("second_cut must be secant or tangent")
    z=[sp.Matrix(point) for point in parameters]
    weights=[]
    for i,j,k in ((0,1,2),(1,0,2),(2,0,1)):
        value=(d*f[j]*f[k]-c*h[j]*h[k] if second_cut=="secant"
               else h[j]*f[k]+f[j]*h[k])
        weights.append(denominators[i]*value)
    return sp.Matrix([list(weights[0]*z[0]*z[i].T-weights[i]*z[i]*z[0].T)
                      for i in (1,2)])

def check_three_sheets(cut):
    vs=list(map(sp.Integer,(1,4,7)))
    us=list(map(sp.Integer,(2,3,5)))
    pairs=[(0,1),(0,2),(1,2)]
    if cut=="tt":
        inv=[1/(vs[i]+vs[j]) for i,j in pairs]
        us=[(inv[0]+inv[1]-inv[2])/2,(inv[0]+inv[2]-inv[1])/2,
            (inv[1]+inv[2]-inv[0])/2]
        weights=[vs[1]+vs[2],vs[0]+vs[2],vs[0]+vs[1]]
        coords=[(u*u,u,1,0) for u in us],[(v,v*v,0,1) for v in vs]
        c=d=None
    else:
        entries=[]
        for i,j in pairs:
            val=us[i]*us[j] if cut=="ss" else us[i]+us[j]
            prod=vs[i]*vs[j]
            entries.append([prod,-1,val*prod,-val])
        a,b,c,d=sp.Matrix(entries).nullspace()[0]
        assert c*d*(a*d-b*c)!=0
        weights=[d-c*vs[j]*vs[k] for j,k in ((1,2),(0,2),(0,1))]
        coords=([(u*u,1,u,0) if cut=="ss" else (u*u,-u,1,0) for u in us],
                [(a*v*v+b,c*v*v+d,0,v) for v in vs])
    parameters=[(1/weight,1) for weight in weights]
    assert len(set(parameters))==3
    rows=factor_rows(parameters,[1]*3,vs,[1]*3,"tangent" if cut=="tt" else "secant",c,d)
    assert rows*sp.Matrix([0,1,0,0])==sp.zeros(2,1)
    # Independently intersect the three actual input lines and recover their kernels.
    annihilators=[]
    for A,B in zip(*coords):
        annihilators.extend(sp.Matrix([A,B]).nullspace())
    common=sp.Matrix.hstack(*annihilators).T.nullspace()
    assert len(common)==1
    x=common[0]
    kernels=[]
    for i,(A,B) in enumerate(zip(*coords)):
        mult=x[3]*A[2]/(x[2]*B[3])*parameters[i][0]
        kernels.append([us[i],1,mult*vs[i],mult])
    assert sp.Matrix(kernels).rank()==2
    kernels[0][2:]=[2*value for value in kernels[0][2:]]
    assert sp.Matrix(kernels).rank()==3

def main():
    a,b,c,d,prod,prod_u,sum_u,v,w=sp.symbols("a b c d P Q S v w",nonzero=True)
    # Omit nonzero factors constant on the triple.
    secsec=prod_u*(d*v-c*prod)/(a*prod-b*v)
    sec_height=secsec*(a*prod-b*v)/v
    assert sp.cancel(sec_height-prod_u*(d-c*prod/v))==0
    tansec=sum_u-(b*v-a*prod)/(c*prod-d*v)
    assert sp.cancel((sum_u-tansec).subs(v,prod/w)-(b-a*w)/(c*w-d))==0
    assert sp.cancel((c*prod-d*v)/v+(d-c*prod/v))==0
    assert sp.cancel((1/(sum_u-v))*(sum_u-v))==1
    s1,t1,s2,t2,x,y=sp.symbols("s1 t1 s2 t2 x y")
    p,q,r,j=sp.symbols("p q r j")
    Z1=sp.Matrix([s1,t1]);Z2=sp.Matrix([s2,t2])
    matrix=sp.Matrix([p,q])*sp.Matrix([[r,j]])
    row=x*Z1*Z2.T-y*Z2*Z1.T
    assert sp.expand(sp.trace(row.T*matrix)
        -x*(p*s1+q*t1)*(r*s2+j*t2)+y*(p*s2+q*t2)*(r*s1+j*t1))==0
    for cut in ("ss","ts","tt"):
        check_three_sheets(cut)
    print("PASS: secant and tangent factor descent and the four-entry linearization")

if __name__=="__main__":
    main()
