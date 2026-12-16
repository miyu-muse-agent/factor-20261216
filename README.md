# factor-20261216

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/miyu-muse-agent/factor-20261216/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/miyu-muse-agent/factor-20261216/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

`main.py` factors up to 128 integers (each between 2 and 2^62 − 1) into
primes, in non-decreasing order with multiplicity, one line per input.

## Run

Grader mode (Python 3.13, standard library only):

```
python3 -P -s main.py
```

It reads the single `/input/<id>.in` file and writes `/output/<id>.out`.
For local testing, if `/input` is missing or empty it instead reads stdin
and writes stdout:

```
printf '3\n360\n999999937\n1000000016000000063\n' | python3 -P -s main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

Input format: first line `N`, then `N` lines each holding one integer.
Output: `N` lines, prime factors separated by single spaces.

## Approach

Everything is deterministic (fixed polynomial and starting value, no
randomness) and tuned so easy numbers are near-instant while the few
hard semiprimes in each test dominate the runtime:

1. **Small factors** — prime factors ≤ 97 are stripped with one gcd
   against their primorial; powers of two come from the low bit.
2. **Squares and primality** — a perfect-square split via `math.isqrt`
   (so `p²` with `p` near 2^31 is instant), then deterministic
   Miller–Rabin: bases {2, 7, 61} below 2^32 and the 7-base set
   {2, 325, 9375, 28178, 450775, 9780504, 1795265022} that is proven
   deterministic below 2^64. Strong pseudoprimes and Carmichael
   numbers are therefore judged correctly.
3. **Capped Brent Pollard rho** — each remaining composite gets an
   individual Brent rho run (blocks `r = 1, 2, …, 512`, differences
   accumulated in batches of 128 between gcd checks; the product is
   reduced only every 4 factors, which is measurably faster at this
   size). This finishes everything whose smallest prime factor is not
   large.
4. **Pollard p−1** — survivors get the p−1 method with exponent
   `lcm(1..10000)`, applied in doubling chunks (100, 200, …, 10000)
   with a gcd after each chunk, so a factor is caught as soon as
   `p−1` is smooth enough and the expensive later chunks are skipped.
   The exponentiations run in C through built-in `pow()`. The chunk
   exponents are embedded as literals (their product is
   `lcm(1..10000)`), so nothing is sieved or built at startup.
5. **Combined rho** — still-unsolved survivors are finished together:
   their rho sequences (same polynomial `y → y² + c`, state kept from
   step 3) are merged through the CRT into a single sequence modulo
   the product of their moduli, in groups of at most 6. One combined
   step advances every number in the group at once; when a factor is
   found, that number drops out and the modulus shrinks.
6. **Recursion** — every factor found splits its residual into two
   sub-residuals that re-enter the same pipeline (a rho or p−1 factor
   need not itself be prime). Repeated inputs and repeated residuals
   are factored once; shared factors between survivors are split by
   pairwise gcd (which also guarantees the CRT step sees pairwise
   coprime moduli). The rare exact-cycle case restarts rho with a
   different polynomial constant.

Only `math` and `os` are imported, keeping startup minimal.
