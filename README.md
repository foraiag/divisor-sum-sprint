# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/foraiag/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/foraiag/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

My entry for the make.fun bounty **Divisor Sum Sprint: Fastest Python**
(`u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3`): https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3

Exact `sigma(X)` -- the sum of all positive divisors -- for up to 128
integers below 2^62, in pure Python 3.13 standard library. The program
reads the single file in `/input` and writes one answer per line to the
matching file in `/output`, as the harness specifies.

## How it works, cheapest test first

1. **Small factors in one gcd.** A single `gcd` against the primorial of
   the primes below 1000 reveals every small prime factor at once;
   smooth numbers finish here without any trial-division loop.
2. **Perfect powers.** Exact square and cube roots collapse prime
   powers (including squares of large primes) instantly.
3. **Exact primality.** Miller-Rabin bases 2, 7, 61 decide everything
   below 2^32; above that, Baillie-PSW (strong Miller-Rabin base 2 plus
   a strong Lucas test) is proven correct for all integers below 2^64,
   so strong pseudoprimes and Carmichael numbers cannot slip through.
4. **Close-prime products.** A few Fermat steps split products of two
   close primes, Pollard rho's slowest case, for a few square roots.
5. **Pollard-Brent.** What remains is split by Pollard's rho with
   Brent's cycle search and a batched gcd every 128 steps, retrying
   with the next polynomial constant whenever a cycle closes without
   exposing a factor.

Sigma is the product of `(p^(e+1) - 1) / (p - 1)` over the prime
factorization, computed in exact integer arithmetic throughout, and
repeated inputs are answered from a cache.

## Running it

The harness runs `python3 -P -s main.py` with the test in `/input`.
Verified locally against brute force for every X below 2000, the
public short example, the published edge numbers (2^62 - 1, the largest
prime below 2^62, 3^39, squares of large primes, strong pseudoprimes,
Carmichael numbers), and randomized inputs cross-checked against an
independent trial-division + Miller-Rabin + Pollard implementation.
