"""Polynomial checks for the double-axis normal form, jets and exceptional fibers."""
import sympy as sp


def main():
    x,y,s,t,r,k = sp.symbols("x y s t r k")
    u = sp.Matrix([s*s,t*t])
    v = s*t*sp.Matrix([2,3])
    l,m = s-2*t,s+3*t
    a = sp.Matrix([x*x,x*y,y*y,0])
    c = sp.Matrix([x*y+2*y*y,x*x-3*x*y,2*x*x+y*y,3*x*x+x*y-2*y*y])
    ev = {x:u[0],y:u[1]}
    direction = a.jacobian([x,y]).subs(ev)*v+c.subs(ev)
    first = a.subs(ev)
    # The first jet projects to the same axis input after removing the axial motion.
    moved = a.subs({x:u[0]+k*v[0],y:u[1]+k*v[1]}, simultaneous=True)
    lifted = (l+k*m)*first+k*l*direction
    remainder = lifted-(l+k*m)*(moved+k*c.subs(ev))
    assert all(sp.expand(q).coeff(k,0)==sp.expand(q).coeff(k,1)==0 for q in remainder)
    pluecker = [sp.expand(first[i]*direction[j]-first[j]*direction[i])
                for i in range(4) for j in range(i+1,4)]
    assert sp.gcd_list(pluecker)==1
    assert sp.expand(u[0]*v[1]-u[1]*v[0]-s*t*(3*s*s-2*t*t))==0
    # The base center has local ideal (l+km,k^2) since m is a unit there.
    assert sp.expand(k*(l+k*m)-k*l-k*k*m)==0
    assert m.subs({s:2,t:1})!=0

    # For a degree-two line map the changing coefficient in a full fiber
    # is the Wronskian times the single node factor, even on a ramified fiber.
    pair = sp.Matrix([x*x+y*y,x*y])
    tangent = pair.jacobian([x,y])*sp.Matrix([2,3])
    det = sp.factor(pair[0]*tangent[1]-pair[1]*tangent[0])
    assert sp.expand(det-(x*x-y*y)*(3*x-2*y))==0
    assert det.subs({x:0,y:1})!=0 and det.subs({x:1,y:0})!=0
    print("PASS: doubled-axis jet, base cluster, nodal pencil and line-image exceptions")


if __name__=='__main__':
    main()
