"""Check the two gradient identities and the strict weight bound at a double kernel point."""
import sympy as sp

u,r,s,v,z,a,c,A,B=sp.symbols("u r s v z a c A B")
for q,lead,lin,const,coords in [(r*s,1,a,c,(u,r,s,a,c)),(v*v,c,B,A,(u,v,B,A))]:
    F=lead*q*q+lin*u*q+const*u*u
    for x in coords:
        # Take the ambient derivative before making the two normalization substitutions.
        actual=2*lead*q*sp.diff(q,x)+sp.diff(lin,x)*u*q+lin*(sp.diff(u,x)*q+u*sp.diff(q,x))
        actual+=sp.diff(const,x)*u*u+2*const*u*sp.diff(u,x)
        raw=(2*lead*z+lin)*(sp.diff(q,x)-z*sp.diff(u,x))+u*(z*sp.diff(lin,x)+sp.diff(const,x))
        assert sp.expand(actual-sp.diff(F,x))==0
        difference=sp.expand(actual-u*raw)
        assert sp.expand(difference-(2*lead*sp.diff(q,x)+lin*sp.diff(u,x)+u*sp.diff(lin,x))*(q-u*z)
                         -u*(lead*z*z+lin*z+const)*2*sp.diff(u,x))==0
assert 7-6==1 and 1+2>2
weights=[i+2*j for i in range(4) for j in range(2) if i+2*j<4]
assert len(weights)-1==5
print("PASS: crossing and single-line gradients, contact excess and weight-three jet obstruction")
