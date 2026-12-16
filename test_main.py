"""Correctness checks for main.sigma: brute force, public examples, traps."""
from main import sigma


def brute(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


def main():
    for n in range(2, 2000):
        assert sigma(n) == brute(n), n
    # Public example from the brief.
    cases = [2, 12, 999999937, 1000000016000000063, 2**61, 720720, 2**62 - 1]
    expect = [3, 28, 999999938, 1000000018000000080, 4611686018427387903,
              3249792, 6148914702689763328]
    assert [sigma(n) for n in cases] == expect
    # Edge / trap numbers named in the rules; sigma via known factorisations.
    def sig_from(factors):
        s = 1
        for p, e in factors:
            s *= (p ** (e + 1) - 1) // (p - 1)
        return s

    assert sigma(2**62 - 57) == 2**62 - 56  # largest prime in range
    assert sigma(3**39) == sig_from([(3, 39)])
    assert sigma(999999937**2) == sig_from([(999999937, 2)])
    assert sigma((2**31 - 1) ** 2) == sig_from([(2**31 - 1, 2)])
    assert sigma((1009 * 1013) ** 2) == sig_from([(1009, 2), (1013, 2)])
    assert sigma(1009**4) == sig_from([(1009, 4)])
    assert sigma(561) == sig_from([(3, 1), (11, 1), (17, 1)])  # Carmichael
    assert sigma(2047) == sig_from([(23, 1), (89, 1)])  # spsp base 2
    assert sigma(3215031751) == sig_from([(151, 1), (751, 1), (28351, 1)])
    # Smallest strong pseudoprime to the first 7 primes.
    assert sigma(341550071728321) == sig_from(
        [(10670053, 1), (32010157, 1)])
    assert sigma(4294967297) == sig_from([(641, 1), (6700417, 1)])
    assert sigma(2789 * 1277) == sig_from([(1277, 1), (2789, 1)])
    assert sigma(1001) == sig_from([(7, 1), (11, 1), (13, 1)])
    # A sum past 2^64: 2^a 3^b 5^c ... highly composite near the top.
    n = 2**10 * 3**6 * 5**4 * 7**3 * 11**2 * 13 * 17
    assert n < 2**62
    assert sigma(n) == sig_from([(2, 10), (3, 6), (5, 4), (7, 3),
                                  (11, 2), (13, 1), (17, 1)])
    print("all correctness checks passed")


if __name__ == "__main__":
    main()
