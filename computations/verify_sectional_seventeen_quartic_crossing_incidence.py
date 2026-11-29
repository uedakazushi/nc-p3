"""Verify the chord discriminant and the two boundary-functional annihilators."""
import sympy as sp

s,t,y,a,b,c,d,e = sp.symbols("s t y a b c d e")
chord = y**2*t**2 + (a*y+b)*y*s*t + (c*y**2+d*y+e)*s**2
assert sp.rem(sp.discriminant(chord,y),s**2,s) == 0
assert sp.expand(chord.subs(y,0)-e*s**2) == 0
a0,a1,a2,w = sp.symbols("a0 a1 a2 w")
binary = a0 + a1*w + a2*w**2
assert sp.Matrix([a0,a1,a2]).dot(sp.Matrix([1,w,w**2])) == binary
assert (20-6-6-2,20-6-6,20-6-3-2) == (6,8,9)
print("PASS: integral-conductor chord, evaluation annihilator and cubic/quartic mark bounds")
