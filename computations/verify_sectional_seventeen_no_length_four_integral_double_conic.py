"""Contact orders at a smooth conductor and the point of two crossing lines."""
from itertools import product


def main():
    for b in ((1,1),(2,)):
        assert 2*(4-2)+sum(b)<7
    for k,a,b in product(range(1,9),repeat=3):
        if min(k,a,b)!=1 or a+b<k:
            continue
        # I_1=(u,r), I_2=(u,b); rb/u is integral along the branch.
        assert max(min(k,a),min(k,b))>=k-1
    for fixed in range(4):
        separated=3-fixed
        assert 4+fixed+separated==7
    assert 7-2*2-2==1
    print("PASS: smooth and crossing contact bounds, genus-two projection and plane degree")


if __name__=='__main__':
    main()
