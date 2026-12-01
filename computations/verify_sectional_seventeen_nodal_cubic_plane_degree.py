"""Check the relative evaluation degree and the available marks in the low-degree cases."""
chi_J=1+(9+7)//2
degree_after_centre=chi_J-3-1
assert degree_after_centre==5
for e,expected in ((1,4),(2,3),(3,2),(4,1),(5,0)):
    assert degree_after_centre-e==expected
assert 8-2*2==4>3
for basepoint,cap in [(0,17),(1,18)]:
    assert 2*3+(degree_after_centre-2)*3+2+basepoint==cap<20
print("Relative plane degrees, generic axis multiplicity and the low-degree mark bounds verified.")
