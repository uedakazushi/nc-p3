"""Check the exceptional degree splits and the stationary intersection divisor."""
for multiplicity, children in ((2,(2,)), (2,(1,1)), (1,(1,)), (1,())):
    strict = multiplicity - sum(children)
    assert strict >= 0
# Children listed by direct proximity. A double parent followed by two
# satellite-related simple centers has only one positive terminal component.
def positive(weights, children):
    return [i for i, weight in enumerate(weights)
            if weight - sum(weights[j] for j in children[i]) > 0]
assert positive((2,1,1), ((1,2),(),())) == [1,2]
assert positive((2,1,1), ((1,2),(2,),())) == [2]
assert positive((2,2,1,1), ((1,),(2,3),(),())) == [2,3]
for xl in (0,1):
    for xq in (0,1):
        total = [5*int(i == xl)+int(i == xq) for i in (0,1)]
        remainder = [n-5*int(i == xl) for i,n in enumerate(total)]
        assert remainder[xq] == 1 and sum(remainder) == 1
print("PASS: positive exceptional branches and the remaining stationary intersection")
