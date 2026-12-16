"""Divisor Sum Sprint: sigma(X) for up to 128 integers X < 2^62.

Pipeline per number (chosen by local benchmarks, see STUDY.md):
  1. Strip prime factors <= 1000 with one gcd against their primorial
     (a single C-level gcd replaces 168 trial divisions).
  2. Deterministic Miller-Rabin for < 2^64 (the proven 7-base set,
     large bases first so strong pseudoprimes to small bases fail on
     the first round; bases 2/7/61 below 4,759,123,141).
  3. Perfect-square check via isqrt (prime squares would otherwise
     cost a full Pollard-rho search), then a few Fermat steps for
     close factor pairs.
  4. Pollard-Brent rho, gcd batched every 64 steps (128 once the
     search radius passes 4096, where overshoot waste is negligible
     against the remaining search but gcd calls are not), the
     difference product accumulated unrolled 8 steps between
     reductions.
     The polynomial constant and start derive from n (never the
     x^2+1-from-2 walk some inputs defeat); on failure it retries
     with the next constant.
Sigma is assembled multiplicatively from the factorisation, in
exact Python integers (answers can pass 2^64). Duplicate inputs
are answered from a cache.

Input: the sole file in /input (<id>.in), answers to
/output/<id>.out; falls back to stdin/stdout when /input is absent.
"""
import os
import sys
from itertools import repeat
from math import gcd, isqrt

# Primes up to 1000 and their product (primorial).
_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
          61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127,
          131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193,
          197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269,
          271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349,
          353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431,
          433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503,
          509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599,
          601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673,
          677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761,
          769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857,
          859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947,
          953, 967, 971, 977, 983, 991, 997)
_PRIMORIAL = 19590340644999083431262508198206381046123972390589368223882605328968666316379870661851951648789482321596229559115436019149189529725215266728292282990852649023362731392404017939142010958261393634959471483757196721672243410067118516227661133135192488848989914892157188308679896875137439519338903968094905549750386407106033836586660683539201011635917900039904495065203299749542985993134669814805318474080581207891125910


def _is_prime(n):
    if n < 4759123141:
        # Deterministic below 4,759,123,141. No trial-division
        # prelude: callers reach here only after the primorial gcd
        # stripped every factor <= 1000, so it could never fire;
        # bases >= n reduce mod n below (2, 3, 61 stay correct).
        bases = (2, 7, 61)
    else:
        # Deterministic for n < 2^64; large bases first.
        bases = (325, 9375, 28178, 450775, 9780504, 1795265022, 2)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in repeat(None, s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _brent(n):
    """A nontrivial factor of composite n, by Pollard-Brent rho."""
    c = 1 + n % 997
    while True:
        y = 2 + n % 1000
        r = 1
        q = 1
        g = 1
        x = ys = y
        while g == 1:
            x = y
            for _ in repeat(None, r):
                y = (y * y + c) % n
            k = 0
            batch = 128 if r >= 4096 else 64
            while k < r and g == 1:
                ys = y
                lim = batch if r - k > batch else r - k
                if lim >= 8:
                    for _ in repeat(None, lim // 8):
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        q %= n
                    for _ in repeat(None, lim % 8):  # batch tail
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                else:
                    for _ in repeat(None, lim):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                g = gcd(q, n)
                k += lim
            r *= 2
            if r > 1 << 23:  # far past any expected search; retry fresh
                break
        if g == n:  # batch caught both factors: replay singly
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1


def _factor(n, out):
    """Add the prime factorisation of n into dict out (prime -> exp)."""
    if n == 1:
        return
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _SMALL:
            if p * p > g:
                break
            if g % p == 0:
                while n % p == 0:
                    out[p] = out.get(p, 0) + 1
                    n //= p
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
        if g > 1:  # what remains of the gcd is a single prime <= 1000
            while n % g == 0:
                out[g] = out.get(g, 0) + 1
                n //= g
        if n == 1:
            return
    if n <= 1000000 or _is_prime(n):  # no factor <= 1000: small means prime
        out[n] = out.get(n, 0) + 1
        return
    root = isqrt(n)
    if root * root == n:
        sub = {}
        _factor(root, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    a = root + 1  # Fermat: a few steps catch close factor pairs
    b2 = a * a - n
    for _ in repeat(None, 16):
        b = isqrt(b2)
        if b * b == b2 and b > 0:
            _factor(a - b, out)
            _factor(a + b, out)
            return
        b2 += 2 * a + 1
        a += 1
    d = _brent(n)
    _factor(d, out)
    _factor(n // d, out)


_cache = {}


def sigma(n):
    s = _cache.get(n)
    if s is None:
        out = {}
        _factor(n, out)
        s = 1
        for p, e in out.items():
            s *= (pow(p, e + 1) - 1) // (p - 1)
        _cache[n] = s
    return s


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
    else:
        name = None
        data = sys.stdin.buffer.read()
    nums = data.split()
    answers = [str(sigma(int(tok))) for tok in nums[1:]]
    text = "\n".join(answers) + "\n"
    if name is not None:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
