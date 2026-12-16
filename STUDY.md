# Study notes — Divisor Sum Sprint

## The brief, as graded (requirements + rules, fetched 2026-12-16)

- `main.py` at repo root, Python 3.13 `python3 -P -s main.py`, standard
  library only, repo at most 1 MiB, 1 CPU, 1024 MB, no network.
- Input is NOT stdin: the sole file in `/input` (`<id>.in`) holds N
  (1..128) then N integers X, 2 <= X <= 2^62-1; answers (sigma(X), one
  per line, exact, may pass 2^64) go to `/output/<id>.out`. Stdin is
  closed. (This entry also falls back to stdin/stdout locally.)
- 10 hidden tests, ~1,000 numbers, 1.4 s wall cap each. At most ~7
  numbers per test have both prime factors above 2^28 and ~11 above
  2^24, so hard semiprimes are rationed; the rest are primes (up to
  2^62-57), smooth numbers, prime powers, squares, uniform draws.
- Traps named in the rules: strong pseudoprimes to small/fixed base
  sets, Carmichael numbers, products where few-base Miller-Rabin
  errs often, numbers where Pollard rho with x^2+1 from 2 (Brent or
  Floyd) ends without a factor, close-prime products a float sqrt
  takes for a square, sigma past 2^63 and 2^64.
- Scoring: pass every hidden test, then least CPU time net of a
  do-nothing control; later entries need a 95%-confidence edge.
  Blind rounds: no live scores/ranks to study, so the brief and
  local benchmarks are the study material. Reference: 0.18-0.30 s
  slower run per hidden test on the graders, 1.70 s CPU over 10.

## Where the time goes

A hard semiprime (both factors near 2^31) needs ~1.25*sqrt(p)
Pollard-rho steps in a pure-Python loop — that dwarfs everything
else (a prime costs 7 C-level `pow` modular exponentiations; small
factors are one gcd). So the design optimises, in order: rho inner
loop, avoiding rho when a shortcut applies (small factor, prime,
square, close factors), and only then primality/I/O overhead.

## Candidates benchmarked locally (throttled shared VM; ratios only)

Hard set: 7 semiprimes, both factors near 2^31. Total time:

| approach | time |
|---|---|
| Floyd rho | 1892 ms |
| Brent, gcd batch 32 | 979 ms |
| Brent, gcd batch 64 | 810 ms |
| Brent, gcd batch 128 | 679 ms |
| Brent, gcd batch 256 | 919 ms |
| Brent batch 128, q reduced every 8 steps | 656 ms |
| Brent batch 128, q reduced every 2/4/16 steps | 1013 / 1038 / 1810 ms |

Micro-benchmarks of the inner loop agreed: accumulating the
difference product unrolled 8 steps between `% n` reductions beats
reducing every step, and `itertools.repeat` beats `range`. SQUFOF
was dropped: its per-iteration cost (isqrt plus several big-int
ops) is far above a rho step at this size, and Pollard p-1 /
Williams p+1 only win when p-/+1 is smooth, which random hard
factors are not. Trial division to 2^31 is impossible; ECM's
per-step cost in Python loses to rho for p <= 2^31. Multiprocessing
cannot help: 1 CPU and CPU time is what is scored.

Small-factor stripping, per number: trial-division loop to 100 /
1000 / 10000 cost 4.3 / 87.7 / 855 us; one `gcd` against the
primorial of the same primes cost 1.0 / 2.9 / 85 us. Primorial to
1000 wins; to 10000 the 14k-bit gcd costs more than the rho steps
it saves (a factor <= 10000 is found by rho in ~125 steps anyway).

Full pipeline on a representative 123-number mix (7 hard
semiprimes ~2^31x2^31, 11 semiprimes >2^24, 30 primes near 2^62,
30 uniform, 20 smooth, 10 prime squares, 5 prime cubes, named
traps), best of 3 interleaved rounds:

| variant | time |
|---|---|
| primorial 100, Brent qbatch-8 | 2212 ms |
| primorial 1000, Brent qbatch-8 | 956 ms |
| primorial 10000, Brent qbatch-8 | 1487 ms |
| primorial 1000, Brent plain q | 1341 ms |
| primorial 1000, m=64 | 1006 ms |
| primorial 1000, m=256 | 1107 ms |
| primorial 1000, Fermat 0 / 16 / 64 steps | 1328 / 1189 / 2001 ms |

(VM throttling makes absolutes noisy; the ordering of the big
effects — qbatch, primorial-1000, batch 64-128, few Fermat steps —
was consistent.)

## Chosen design (main.py)

1. One primorial-1000 gcd strips small factors; extraction loops
   only over primes up to sqrt(remaining gcd).
2. Deterministic Miller-Rabin: bases 2/7/61 below 4,759,123,141,
   else the proven 7-base set for < 2^64 with large bases first, so
   the small-base pseudoprime traps fail on round one. No random
   bases (the rules plant products where those err often), and the
   same bytes come out on both graded runs.
3. isqrt square check (prime squares skip rho entirely; exponents
   double), then 16 Fermat steps for close factor pairs.
4. Pollard-Brent, gcd batch 64 (less overshoot waste than 128 on
   mid-size factors, gcd cost still negligible), difference product
   unrolled 8 steps between reductions, polynomial constant and
   start derived from n — never the x^2+1-from-2 walk the rules
   say some inputs defeat — with retry on the next constant if a
   walk ends without a factor.
5. Sigma assembled multiplicatively in exact integers; duplicate
   inputs served from a cache.

## Revision (2026-12-16, after makefun check)

Two check failures fixed: a committed `__pycache__/*.pyc` was
removed and `.gitignore` (`__pycache__/`, `*.pyc`) added; and
`main.py` got a measured revision instead of a single write:

1. Adaptive Brent gcd batch: 64 steps while the search radius
   `r < 4096`, 128 beyond it. The hard-set table above already
   showed batch 128 beating 64 (679 vs 810 ms) but 64 was kept
   for mid-size factors, where a 128-step batch overshoots the
   collision and wastes steps; once `r >= 4096` the factor is
   large, overshoot is negligible against the remaining search,
   and halving gcd calls wins. `k` now advances by the actual
   batch length (`k += lim`, previously a hard-coded 64), and a
   batch tail of `lim % 8` steps is stepped singly, so a batch
   length that is not a multiple of 8 can no longer silently
   skip rho steps.
2. The 12-prime trial-division prelude in `_is_prime`'s small
   branch was deleted: `_factor` only calls it after the
   primorial gcd stripped every factor <= 1000, so it could
   never fire. Bases 2/7/61 alone (with bases >= n reduced mod
   n) were verified against trial division for every n in
   2..19999, and still reject 561, 2047, 3215031751,
   341550071728321 and 3825123056546413051.

A/B benchmark, old vs revised in one process, 3 interleaved
rounds each, identical checksums (throttled VM, ratios only):

| set | old best | new best |
|---|---|---|
| 7 hard semiprimes ~2^31 x 2^31 | 578 ms | 512 ms |
| mix of 67 (hard + 2^62 primes + uniform + small primes) | 691 ms | 669 ms |
| 60 primes near 4x10^9 | 1.3 ms | 1.4 ms (noise; dead code) |

Re-verified after the revision: `test_main.py` passes, sigma
matches brute force for all n in 2..4999, and 60 random
known-factorisation constructions across the range match.

## Correctness evidence

`test_main.py`: sigma vs brute force for all n in 2..1999; the
brief's 7-number public example exactly; named traps (561, 2047,
3215031751, 341550071728321, 4294967297, 2789x1277, (2^31-1)^2,
1009^4, 3^39, 2^62-57 prime, a sigma past 2^64) against known
factorisations. All pass.
