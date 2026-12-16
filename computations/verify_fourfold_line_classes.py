"""Fourfold line lifts: check the resonant conversion and the rank two one-form."""
import sympy as s

a, X, Y, Z = s.symbols('a X Y Z')
V = range(4)
u, x, y, t = V


def check_resonance():
    # a^4 = -1. Rows index length two words with the second word fixed.
    def reduce_a(z):
        num, den = s.cancel(z).as_numer_denom()
        assert s.gcd(den, a**4 + 1) == 1
        return s.rem(num, a**4 + 1, a)

    i = a**2
    base = {}
    for tail, c in zip(((x,y,t),(x,t,y),(y,x,t),(y,t,x),(t,x,y),(t,y,x)),
                       (-1,1/a,1/i,-1/a,-1,1/i)):
        w = (u,) + tail
        for j in V:
            base[w] = (-1)**j*c
            w = w[1:] + w[:1]
    base.update({
        (x,x,x,y):i*X, (x,x,y,x):-X, (x,y,x,x):-i*X, (y,x,x,x):X,
        (x,y,x,y):i*Y, (y,x,y,x):i*Y,
        (x,y,y,y):i*Z, (y,x,y,y):-Z, (y,y,x,y):-i*Z, (y,y,y,x):Z,
    })
    for j in V:
        scale = lambda n: (1, a**(-n), a**n, 1)
        rows = s.zeros(16, 16)
        for word, c in base.items():
            m, n, p, q = word[j:] + word[:j]
            rows[4*p+q, 4*m+n] = c*scale(j)[m]*scale(j+1)[n]
        R = s.zeros(6,16)
        for k, (m, n) in enumerate(((x,y),(x,u),(x,t),(y,u),(y,t),(u,t))):
            R[k,4*m+n] = 1
            R[k,4*n+m] = 1 if k == 0 else -1
        R[5,4*x+x], R[5,4*x+y], R[5,4*y+y] = -i*X/a, -i*a*(-1)**j*Y, i*a*Z
        # Use yx as the first pivot so xy can occur in the last row.
        piv = [4*y+x,4*x+u,4*x+t,4*y+u,4*y+t,4*u+t]
        assert R[:,piv] == s.eye(6)
        coeff = rows[:,piv]
        assert all(reduce_a(b) == 0 for b in rows-coeff*R)
        minor = coeff[[4*m+n for m,n in ((u,t),(y,t),(y,u),(x,t),(x,u),(x,y))],:]
        assert not X in minor.det().free_symbols and not (minor.det().free_symbols & {Y,Z})
        assert s.gcd(reduce_a(minor.det()),a**4+1) == 1
    print("Q[a]/(a^4+1)[X,Y,Z]: four relation spaces, 4 invertible minors")


def check_forms():
    x,y,w,z,c,h = s.symbols("x y w z c h")
    d = lambda f: s.Matrix([f.diff(v) for v in (x,y,w,z)])
    P = (x*y)**2*(d(w/x+z/y)+c*(d(y)/y-d(x)/x))
    for forms, residues in (
        ((x,y,x+h*w,y+h*z),(-1/h-c,-1/h+c,1/h,1/h)),
        ((x,y,x*y+h*(w*y+z*x)),(-1/h-c,-1/h+c,1/h))):
        f = s.prod(forms)
        value = sum((b*f*d(g)/g for b,g in zip(residues,forms)),s.zeros(4,1))
        assert sum(b*s.Poly(g,x,y,w,z).total_degree() for b,g in zip(residues,forms)).expand() == 0
        assert all(s.cancel(v).subs(h,0) == 0 for v in value-P)
    print("QQ: both logarithmic limits with arbitrary c")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check_resonance()
    check_forms()
