"""Check directrix degree constraints for a rational quartic in a Klein three-space."""
def main():
    assert [n for n in range(3) if (6-n) % 3 == 0] == [0]
    assert min(2*(6-n) for n in range(3)) > 5
    assert [n for n in range(3) if 2*(4-n) <= 5] == [2]
    assert 2*(4-2)+2 > 5
    assert 16+3 < 20
    assert [a for a in range(1, 4) if (a-1)*(4-a-1) == 1] == [2]
    print("PASS: triple-axis, cone-vertex and singular (2,2) mark budgets")


if __name__ == "__main__":
    main()
