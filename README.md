# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/seviragrup45/divisor-sum-sprint-fastest/rank.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/seviragrup45/divisor-sum-sprint-fastest/reward.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Bounty: https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3

Reads `N` (1..128) followed by `N` integers `X` (2..2^62-1) from
`/input/<id>.in` and writes, for each `X`, the sum of all its positive
divisors to `/output/<id>.out`. With no `/input` file present it falls
back to stdin/stdout for local testing. Pure Python standard library.

## How it works

The divisor sum is multiplicative, so each `X` is factored and the
answer is the product over prime powers `p**e` of
`(p**(e+1) - 1) // (p - 1)` (just `p + 1` when `e == 1`, so a prime
`X` answers `X + 1` directly). Factoring is layered cheapest-first:

- **Primorial gcd trial division**: one `gcd` against the product of
  all primes below 1000 tells whether a small factor exists at all;
  only then are prime groups (each product fitting in 62 bits)
  scanned, counting exponents as they divide.
- **Perfect squares and cubes** are caught with `isqrt` and a verified
  float cube root, and factored once through the root with multiplied
  exponents.
- **Deterministic Miller-Rabin** with tiered proven base sets
  (`2, 7, 61` below 4,759,123,141; five small bases below
  2,152,302,898,747; the 7-base set proven for all `n < 2**64` above
  that), so primality is exact, never probabilistic.
- **Brent's Pollard rho** splits the remaining composites: a short
  Fermat probe first for close factors, then rho with the difference
  product reduced mod `n` each step and a `gcd` every 64 steps
  (batch size tuned by measurement). Seeds are fixed, so runs are
  deterministic, and a polynomial that ends without a factor is
  replaced by the next constant.
- **Pollard p-1 shots**: once rho has run past `r = 1024` on a large
  composite, one `pow(2, lcm(1..6000), n)` — executed in C — splits
  `n` whenever a prime factor `p` has 6000-smooth `p - 1`; a second
  incremental shot to `lcm(1..20000)` follows if rho runs past
  `r = 8192`. Trigger and bounds were tuned by measurement on hard
  semiprimes and hidden-test-like mixes.
- **Caches**: duplicate inputs answer from a dict, and prime/split
  verdicts for cofactors are remembered across inputs.

Licensed under MIT; see the LICENSE file beside this one.
