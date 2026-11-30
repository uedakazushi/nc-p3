"""Check the contact split and the maximal terminal weight in a cubic rank pencil."""

from itertools import permutations, combinations


def verify():
    contacts = set(permutations((1,2,2)))  # root, proper star and third sheet
    for root, star, third in contacts:
        if third == 1:  # possible order of a plane third sheet at an external pair
            assert star+1 > (4-root-1)+1
        if root == 1:
            assert star+1 == 4-root == 3
        elif star+1 <= 4-root:
            assert star == 1 and third == 2
    for profile in ((1,)*7+(0,), (2,)+(1,)*5+(0,0)):
        max_terminal = max(sum(profile[i]-1 for i in chain)
                           for n in range(1,9) for chain in combinations(range(8),n))
        assert max_terminal < 2
    print('PASS: special-plane contact split and cubic rank-pencil terminal obstruction')


if __name__ == '__main__':
    verify()
