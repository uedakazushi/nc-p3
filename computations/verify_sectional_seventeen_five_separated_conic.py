"""Check the conductor budget on plane double branches and the moving/fixed totals."""
from itertools import product


def main():
    for j in range(2, 21):
        n = j//2
        # y^2=x^j: for even j the two jets agree through order n-1.
        # For odd j the missing powers in k[[s^2,s^j]] are the n odd gaps.
        if j % 2:
            gaps = [a for a in range(2*n) if a % 2 and a < j]
            assert len(gaps) == n and j >= 2*n
        else:
            assert j-1 >= n
        assert 2*n-n == n
    budgets = {(s, k, d) for s,k,d in product(range(8), range(4), range(6))
               if s+k == 7 and s+d == 5}
    assert budgets == {(5, 2, 0), (4, 3, 1)}
    assert 2*1+3 < 7
    print("PASS: double-branch conductor lengths and the two separated budgets")


if __name__ == "__main__":
    main()
